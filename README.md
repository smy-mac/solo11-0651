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
python3 -B -m stereo_molecule_wire repair damaged.smw -o delivered.smw
```

图 JSON 示例 `{"atoms":[[10,6,13,0,0],[20,1,0,0,0]],"bonds":[[10,20,1]],"stereo":[]}`。映射示例 `[[10,100],[20,200]]`。原子、键及映射行允许乱序，无向键和双键标记允许颠倒端点。解码 JSON 按规范顺序写出。每条命令最多一个输入路径可用 `-` 表示 stdin。非普通文件输入的等待期限为 30 秒，普通文件的读写依赖本地文件系统返回。`equivalent` 将合法比较结果输出为 JSON 布尔值。输入、状态或 I/O 故障使用非零退出码并在 stderr 报错。

`repair` 是**显式启用**的位修复入口（别名 `recover`、`restore`，亦可 `python3 -B -m stereo_molecule_wire.repair damaged.smw -o delivered.smw`）；日常 `verify`、`decode` 仍只按原规则处理原始输入。它面向“16 字节文件头与末尾 CRC 未受损、载荷至多两个不同位翻转”的介质故障：先按声明严格读入完整一份（请求至多 64 KiB、支持短读；截断、尾随字节、越界/超限声明分别以 `truncated`、`trailing_bytes`、`payload_length`/`count_limit` 等明确失败，超限声明在按声明读取或分配载荷之前拒绝）；输入本身已通过完整校验时，交付字节与输入逐字节相同。否则枚举与输入相差恰好一位或两位的全部文件位掩码，用 CRC-32 的线性关系收窄候选，再逐个交给现有完整 `Decoder`（CRC、分帧、字段、价态/立体语义、规范森林）终判；校验和吻合但结构、立体语义或规范表示有误的候选一律不算有效。候选只存在于内存，绝不写磁盘暂存；唯一结果才走下面的正常原子发布事务。修复专属退出码与 stderr 类别供调用方区分：`0` 已交付（含输入本就合法）；`1` 常规输入/状态/I/O 故障；`2` `repair_ambiguous`（存在多个合法恢复，目标不动）；`3` `repair_no_candidate`（没有任何一/两位邻居通过完整校验，目标不动）；`4` `repair_conflict`（自修复开始收件起，目标的内容或缺席状态已被合作写者改变，后来的交付被保住）。

修复在读完输入到达 EOF 之前不触碰目标，旧文件始终可供下游读取。目标快照在开始收件时取得；锁内、替换之前用同一把 `.smw1-` 合作排他锁复核快照，因此“判定变化到替换完成”与现有同目标写者约束一致：暂停管道期间另一个 `encode` 成功交付后，修复完成时必报 `repair_conflict` 且不覆盖新目标；没有竞争时，替换前中断（含 SIGKILL）保留旧目标与残留暂存，用同一副本重跑即可清暂存并完成发布。输出别名、目标类型、`output_busy` 与 `publication_unconfirmed` 语义与其他命令完全相同。空图同样适用（合法空图原样交付）。

位修复的端到端可执行回归（固定三元碳环向量第 17、18 字节故事、仓库三个固定向量、种子 43127 的 16 份 448 原子/384 键/32 双键标记结构逐字节唯一修复并按各自映射 `renumber` 后用独立 oracle 核对原子与两类立体标记、4096 个碳-12 原子歧义样例的拒绝与保留、暂停管道期间的正常交付冲突、SIGKILL 后重发，以及 tracemalloc 内存协议）运行：

```sh
python3 -B tools/verify_repair.py --report-dir /tmp/smw-repair-report
```

内存测量按任务约定：预生成歧义大样例；预热一轮后，用新进程和新目标重做三轮，每轮在入口模块导入后、请求开始前启动 `tracemalloc`，统计从打开输入到请求返回的 Python 分配峰值，三轮最大值须 ≤ 12 MiB；报告 JSON（`repair-regression-report.json` 及 SHA-256）记录每轮峰值、退出码与全部检查。加 `--skip-memory` 可只跑功能回归，`--keep DIR` 保留全部产物。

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

位修复的库入口在 `stereo_molecule_wire.repair`：`repair_wire(bytes) -> bytes` 对完整输入字节返回唯一可交付字节（合法输入原样返回），歧义时抛 `RepairAmbiguous`、无候选时抛 `RepairNoCandidate`；`find_valid_repairs(wire, limit=2)` 返回通过完整校验的候选；`repair_request(source, target, inputs, checkpoint=...)` 与 CLI 共用一次读入、冲突快照和原子发布事务，`RepairConflict` 表示目标在收件期间被合作写者改变。

## 离线验证

```sh
python3 -B -m unittest discover -s tests
python3 -B tools/verify_baseline.py --report-dir /tmp/smw-report
```

基线先编译检查源码并运行全量单元测试，再以真实文件发布、同目标争用和 SIGKILL 验证恢复。两个独立工作进程每轮各处理八包，共一轮预热、三轮实测。计时包含生产路径的两次发布及复读、重编号、等价验证和连通组提取，也包含连通组产物发布。逐包独立核验在计时区间之外。末行是 `systems-baseline-v1` JSON，内嵌完整子进程日志、原始轮次及工作进程 RSS。指定报告目录时也保存 JSON 和 SHA-256。所有运行文件使用临时目录。运行环境应由调用方提供资源隔离和断网，报告记录可探测事实。

位修复能力另有独立回归 `python3 -B tools/verify_repair.py`（见上文“位修复”），其末行是 `smw-repair-regression-v1` JSON；它包含全量 `unittest discover`、16 份种子结构的唯一修复与换号 oracle 核对、歧义样例、管道竞争与 SIGKILL 场景，以及一轮预热加三轮新进程的 tracemalloc 峰值测量（上限 12 MiB）。
