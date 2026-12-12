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
python3 -B -m stereo_molecule_wire handover old.smw --map map.json -o delivered.smw
python3 -B -m stereo_molecule_wire unhandover delivered.smw inverse.json -o restored.smw
```

`handover` 显式开启交接：输入可为图 JSON、完整 SMW1 或已交付的 SMW2 文件，按 `--map`（旧号到新号的单射映射）换号并发布。只要结果能由 SMW1 表示，产物就是现有编码器生成的规范 SMW1 字节（含空图）；仅当换号后的规范森林超过 SMW1 的深度上限、现有 `encode`/`renumber` 会报 `depth_limit` 时才写出 [SMW2 交接格式](FORMAT.md#smw2-交接格式)。SMW2 携带完整映射，接收方可用 `unhandover` 读回。对已交付文件再次 `handover` 必须给出 `--map`：既可重复该文件自身的映射，也可把它当作下一轮旧号到新号的映射继续换号，新文件仍保存最初到最终的完整映射。若逆映射后的原图可由 SMW1 表示，再次交付的产物须与最初的 SMW1 文件逐字节相同。SMW2 二进制最多 128 KiB，与 SMW1 一样以头声明全部计数和载荷长度，超限声明在读取载荷前拒绝。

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
