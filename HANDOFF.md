# SMW1 交接帧（持久管道）

SMW1 单包入口要求一个流恰好包含一份结构并在 EOF 交付。交接帧（SMW1 handoff
framing, version 1）让多条独立结构复用同一条不关闭的本地管道：写入方可以在一份
结构传完前退出，接替的写入方直接写下一份，收件进程不脱离管道。本格式只依赖
Python 3.11 标准库的 `struct` 与 `zlib`，独立工具无需本库即可生成和读取相同字节。

## 字节布局

管道内容是零个或多个首尾相接的记录，没有记录终止符，边界完全由长度声明给出：

```text
handoff-stream := record*
record         := prefix || packet || trailer
prefix         := u32le(length)
packet         := 完整合法的 SMW1 单包（16 字节头 + 载荷 + 4 字节 SMW1 CRC）
trailer        := u32le(crc32)
```

- `length` 是 `packet` 的字节数。合法范围 `20 ≤ length ≤ 153592`；一条记录在管道
  上至多占用 150 KiB（`153600` 字节）。固定宽度整数一律小端。
- `crc32` 是对**整个 packet** 计算的 `zlib.crc32(packet, 0) & 0xffffffff`，覆盖
  SMW1 自身的头、载荷和 SMW1 CRC，与 SMW1 内部 CRC 相互独立。
- 没有转义、没有对齐填充、没有全局头。空图（20 字节 SMW1 单包）是合法 packet，
  对应 28 字节记录，可以单独交付。
- 写入方一次交接只写一条完整记录。接替写入方不需要任何标记，直接从下一条记录的
  4 字节长度前缀开始写即可。

独立工具的最小生成器：

```python
import struct, zlib

def handoff_record(smw1_packet: bytes) -> bytes:
    assert 20 <= len(smw1_packet) <= 153592
    return (struct.pack('<I', len(smw1_packet)) + smw1_packet
            + struct.pack('<I', zlib.crc32(smw1_packet) & 0xffffffff))
```

独立工具的最小读取器（单记录、无故障恢复）：

```python
import struct, zlib
from stereo_molecule_wire import Decoder

def read_record(buf, pos):
    (length,) = struct.unpack_from('<I', buf, pos)
    packet = buf[pos + 4: pos + 4 + length]
    (outer,) = struct.unpack_from('<I', buf, pos + 4 + length)
    assert outer == zlib.crc32(packet) & 0xffffffff
    decoder = Decoder()
    decoder.feed(packet)
    graph = decoder.finish()          # 内层 SMW1 规范性检查
    return graph, pos + 8 + length
```

## 语义规则

1. 一份结构只有在外层 CRC 匹配且内层 SMW1 完整通过单包入口的全部检查（包括精确
   EOF、SMW1 CRC、字段范围、图语义、规范森林）后才交付。
2. 记录按到达顺序交付，无需等待整条管道 EOF 或下一份开始；每次 `feed` 返回本次
   新产生的事件，合法图与故障报告交错出现但顺序确定。
3. 交接末尾缺少一个字节时，即使内层 SMW1 本身已经完整，也不得提前交付：缺少
   trailer 的记录保持挂起，直至补齐或在整条流 EOF 时报 `truncated`。
4. 内层截断、内层含尾随字节、或重算校验后仍违反图语义的记录必须被拒绝并报告，
   同一管道随后的合法记录仍恰好交付一次。
5. 故障恢复：接收器在保留窗口（见下）内从故障点之前的记录前缀开始，按偏移穷举
   `u32le(length)` 后紧跟 ASCII `SMW1` 的候选位置；每个候选都用独立解码器做完整
   验证，验证通过才认定为新记录边界，因此损坏数据中的巧合字节不会产生误交付。
6. 半份交接遇到整条流 EOF 时报告 `truncated` 错误；之前已交付的结果不受影响。

## 资源与 I/O 边界

- 单次读、写请求至多 64 KiB。允许短读；写返回正的、不超过本次请求长度的进展，
  零进展写入或写入异常立即把本次交接标记为失败（`write_progress` / `write_io`），
  同一输出流仍可发送下一份。
- 除 SMW1 语义校验自身保留的结构状态、已交付图和调用方持有的 I/O 缓冲区外，收发
  两端额外保留的交接原始字节合计至多 64 KiB，包括内部复制和待写数据；不转存磁盘，
  已结束的交接不留下持续增长的状态。
- 恢复扫描保留最近至多 64 KiB 原始字节的滑动窗口；超过窗口的合法大记录在其锚点
  出现时转入流式验证，失败时从仍保留的最旧偏移继续有序扫描。超过 150 KiB 的连续
  未完成数据不产生结构，越过它之后的合法记录仍可恢复。

## 库入口

```python
from io import BytesIO
from stereo_molecule_wire import HandoffSender, HandoffReceiver, HandoffFault

sender = HandoffSender(sink)          # sink.write 接受 ≤64 KiB 并返回实际写入数
sender.send(unseekable_source)        # 源只读一遍；成功才返回，失败抛异常

receiver = HandoffReceiver()
for event in receiver.feed(chunk):    # 任意大小的到达字节，可多次调用
    if isinstance(event, HandoffFault):
        ...                           # 坏记录已被拒绝，会话继续
    else:
        graph = event                 # 完整、合法的 Graph，可当场 renumber
receiver.finish()                     # 管道 EOF；有半份交接时抛 HandoffError
```

`frame_packet(packet)` 对已就绪的 SMW1 字节做单记录封装并先过一遍规范校验。
`HandoffError.category` 给出故障类别（如 `outer_checksum`、`record_limit`、
`truncated`、`write_progress`），内层 SMW1 故障沿用 `WireError` 的类别名。
