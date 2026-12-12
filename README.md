# stereo-molecule-wire

SMW1 是用于离线交换有标号分子图的自有二进制格式。库保存显式原子属性、无向键及相对于邻居 ID 顺序的立体奇偶，按固定规则检查显式价态。适用范围是有限元素表中的结构记录。格式布局、语义边界及错误类别见 [SMW1 格式说明](FORMAT.md)。

## 命令行

使用 Python 3.11 或更新版本的标准库。在源码目录执行以下命令。

```sh
python3 -B -m stereo_molecule_wire encode graph.json -o sample.smw
python3 -B -m stereo_molecule_wire decode sample.smw -o decoded.json
python3 -B -m stereo_molecule_wire verify sample.smw
python3 -B -m stereo_molecule_wire renumber sample.smw map.json -o renumbered.smw
python3 -B -m stereo_molecule_wire component sample.smw 10 -o component.smw
python3 -B -m stereo_molecule_wire equivalent sample.smw renumbered.smw --map map.json
```

图 JSON 示例 `{"atoms":[[10,6,13,0,0],[20,1,0,0,0]],"bonds":[[10,20,1]],"stereo":[]}`。映射示例 `[[10,100],[20,200]]`。原子、键及映射行允许乱序，无向键和双键标记允许颠倒端点。解码 JSON 按规范顺序写出。每条命令最多一个输入路径可用 `-` 表示 stdin。非普通文件输入的等待期限为 30 秒，普通文件的读写依赖本地文件系统返回。`equivalent` 将合法比较结果输出为 JSON 布尔值。输入、状态或 I/O 故障使用非零退出码并在 stderr 报错。

`-o` 指向调用方控制目录中的普通本地文件或尚未存在的路径。目标为符号链接、特殊文件或与任一输入是同一个 inode 时会报错。`.smw1-` 前缀保留给稳定锁和暂存。相同目标的合作写者使用非阻塞排他锁，冲突返回 `output_busy`。调用方应保证输入稳定，并避免非合作进程修改目标、锁、暂存及路径。写入、校验和暂存同步全部成功后才原子替换目标，随后同步父目录。替换前失败保留原目标或其缺席状态。替换后目录同步失败报告 `publication_unconfirmed`，此时目标可能已经是新版。强杀后可用原输入重跑，锁内清理该目标的残留暂存并重新生成。保障依赖本地文件系统的锁、原子替换及同步语义。

## 库

```python
from io import BytesIO
from stereo_molecule_wire import Decoder, Graph, component, encode, equivalent, renumber

graph = Graph(atoms=[(10, 6, 13, 0, 0), (20, 1, 0, 0, 0)], bonds=[(10, 20, 1)])
sink = BytesIO()
encode(graph, sink)
decoder = Decoder()
sink.seek(0)
for block in iter(lambda: sink.read(4096), b''):
    decoder.feed(block)
assert decoder.finish() == graph
```

流到达 EOF 后调用 `decoder.finish()` 取得不可变 `Graph`。完成和失败都会终止实例，`reset()` 可开始解析新的流。`WireError` 提供 `category`、可用时的零基字节偏移 `offset` 和相关 `ids`。流式编码要求写入端报告每次实际写入长度，二进制读取和写入单次请求至多 64 KiB。库调用方负责外部流的等待和编码输出的发布，CLI 提供文件发布事务。

`renumber` 接受完整单射字典或成对列表，按邻居排列修正标记。`component` 返回包含指定原子的完整连通组。`equivalent(left, right, mapping=None)` 比较全部显式字段，提供映射时先转换左图。图相等性由 ID 和显式标记确定。

## 离线验证

```sh
python3 -B -m unittest discover -s tests
python3 -B tools/verify_baseline.py --report-dir /tmp/smw-report
```

基线先编译检查源码并运行全量单元测试，再以真实文件发布、同目标争用和 SIGKILL 验证恢复。两个独立工作进程每轮各处理八包，共一轮预热、三轮实测。计时包含生产路径的两次发布及复读、重编号、等价验证和连通组提取，也包含连通组产物发布。逐包独立核验在计时区间之外。末行是 `systems-baseline-v1` JSON，内嵌完整子进程日志、原始轮次及工作进程 RSS。指定报告目录时也保存 JSON 和 SHA-256。所有运行文件使用临时目录。运行环境应由调用方提供资源隔离和断网，报告记录可探测事实。

## 收件槽内存对照与回归

多槽离线收件时，64 个 `Decoder` 可能各自持有几乎收齐的 448 原子、384 键和 32 条双键标记结构，却还在等最后一个字节。读取器在解析期间把在途记录保存在紧凑列存储（`array` 数值列）与开放寻址的 u32 键集合中，只在 `finish()` 确认 EOF 且整包验证通过后才物化不可变 `Graph`。`feed()` 返回前已把片段字节复制进解码器自有存储，因此调用方随后覆写、缩短或反复使用同一个 `bytearray` 都不会改写尚未收齐的结构；输入字节只需来一遍，空片段、逐字节送入和多实例交错均支持。

`tests/test_receiver.py` 已纳入 `unittest discover` 可执行回归，覆盖：

- 格式说明中的三元碳环（golden 向量 `VECTORS[0]`）经同一个 `bytearray` 先送入除最后一字节外的内容，再用该缓冲送入最低位翻转的末字节；实际抛出的异常由调用方写入日志，且在它仍是失败实例 `error` 时立即把同一缓冲调整为另一份完整合法包并送给另一实例，两次收件结果分别正确；
- 成功送入片段后立即覆写共享缓冲、空片段、逐字节送入与双实例交错；
- 截断、尾随字节、非最短与越界 ULEB、末字节翻转导致的 CRC 失败，以及 CRC 正确但价态、立体或规范森林有误的包：核对类别、适用的零基字节偏移、关联 ID、报错的那次调用，以及失败隔离、`reset` 后复用和已交付图在别路失败/本路重用后仍可用；
- 种子 43127 的全部 16 份基线依序循环分给 64 路：先让所有实例收到除最后一字节外的内容，再按零基槽号收尾；偶数槽补齐交付，奇数槽补入最低位翻转的末字节，确认 `checksum` 后 `reset` 并送入原包；每份交付图立即用样例自带映射 `renumber`，对照 `tests/oracle.py` 逐项核对原子、键、四邻码和双键标记（每槽 448/384/32，另含 32 个四邻标记原子）。

单次测量轮在准备完成后、创建实例前启动 `tracemalloc`，从创建实例到最后一份换号核对完毕记录 Python 分配峰值，stdout 末行为一行 JSON：

```sh
python3 -B tools/memory_receiver.py
python3 -B tools/memory_receiver.py --root /path/to/frozen-checkout
```

冻结版（默认用 `git archive HEAD` 取出的已验证基线）与改动版使用同一协议脚本、相同规范输入字节和独立预期，各跑一轮预热后再用全新进程各跑三轮：

```sh
python3 -B tools/compare_memory.py --report-dir /tmp/smw-memory-report
```

通过门限为 `max(改动版三轮峰值) <= 0.35 * max(冻结版三轮峰值)`，不满足时退出码非零；报告保存为 `memory-comparison.json` 及其 SHA-256。在本仓库的 2 CPU、2,048 MiB、128 PID cgroup 环境与 Python 3.11.2 下实测：冻结三轮峰值均为 12,391,055 字节，改动三轮均为 1,889,643 字节，`max/max = 0.1525`；逐字节喂入和共享 `bytearray` 喂入模式下比值同样约为 0.16。
