# MoonSynthesis

MoonSynthesis 是用 MoonBit 实现的独立研究汇总数据 Meta 分析库，另提供 JSON 批处理命令。输入每项研究的效应与采样方差，或连续/二分类结局的两组摘要；输出合并效应、区间、异质性、敏感性结果和可交换报告。运行库只依赖 MoonBit 标准库，不调用 Python 或远程统计服务。

## 适用任务

- 系统综述分析者把各研究两组均值、标准差和样本量转换为均值差，再合并并报告不确定性。完整流程见 `examples/quickstart`。
- 研究复现或测量平台接收相互独立的效应记录，重新拟合留一法、按输入顺序累积的结果及预先定义亚组。完整流程见 `examples/sensitivity`。
- 科研报告软件把两组事件数转换为 log RR / log OR，通过稳定 JSON 协议得到结构化统计量、CSV 表格和无主动内容的 SVG 森林图。完整流程见 `examples/binary` 和 `examples/request.json`。

- 证据综合或教学平台输入研究层协变量，以 REML 拟合带截距的混合效应 Meta 回归，输出系数、协方差、区间和指定协变量处的预测；支持多个数值协变量及显式哑变量。见 `examples/modeling`，公开 BCG 数据对照见 [建模验证](docs/modeling.md)。

这些功能要求效应方向、量纲、结局定义和采样单位可比较；输入层只能检查数据结构，不能证明研究独立性或可合并性。

## 0.2.9 森林图行标题修复

研究 `Trial`（组名 `A / B`）和 `Trial / A`（组名 `B`）过去会生成相同的 SVG 行标题。现在两行的 `<title>` 分别为 `Trial / A \/ B` 和 `Trial \/ A / B`。图上可见的研究名不变，`A/B` 这类短标签也保留原样。需要原始字段时可直接读取 JSON 的 `studies` 输出，或按[行标题规则](docs/protocol-security.md#森林图行标题)解码。

## 0.2.7 数值与导出修复

修复大基线下留一法位移被舍入为零、大 τ² 下权重差异丢失，以及连续结局因直接平方标准差造成的精度损失。极小残差先缩放再合计；无法表示的非零 Q、单项 Q 贡献和正 REML 方差显式报错。当一项研究的精度显著高于其余研究时，修正接近单位杠杆值的舍入对 REML 方差估计的影响。CSV 对 Unicode 空白后的公式前缀也加引号保护。建议重新计算受影响的结果。公开接口不变。

## 0.2.6 回归精度与标签校验修复

0.2.5 在不同协变量水平的效应相差悬殊时，可能丢失组内差异，导致残差 Q、REML 方差或预测区间不正确。请用修订版重新拟合此类数据。例如，协变量为 1 的三项效应均为 −10¹⁶，协变量为 0 的两项效应为 −1 和 1，各采样方差均为 0.5。组内残差平方和为 2，固定权重下残差 Q 为 4，REML 方差应为 1/6。详见[计算与验证](docs/modeling.md)。

研究 ID、启用亚组分析时的分组名和回归协变量名不能完全由 Unicode 空白组成；非空白标签保留原文。公共接口和 JSON 结构不变。

## 0.2.5 数值与导出修复

复验本节请在 0.2.5 源码目录执行文末命令；`verify_readme.py` 通过临时工作区引用当前源树，不从注册表取代它。公开 API 与 JSON 字段不变。对旧版中病态设计、极端权重、近似重合的区间、多峰 REML 以及有重名风险的导出，请用修订源码重新计算。

- 逆方差合并按精度选取中心，补偿权重除法、乘积与求和的舍入误差；计算 Q 和诊断行会保留均值的低位，因此直接减去打印出来的均值可能无法复现残差。DL 分母累加成对权重积，PM 由最小方差自适应扩展括根区间，正根复核 `|Q−df| ≤ 1e-10 × df`。
- 回归对列归一化后的加权设计做整体条件检查，显式拒绝秩亏及严重病态设计。近乎精确拟合时复用 QR 因子校正残差，预测保留大系数相消时的低位。REML 自适应细分可疑区间，再比较边界与内部极大值。算法限制见[建模说明](docs/modeling.md)。
- 纯截距回归与 REML 合并共用加权均值和方差；含协变量时用二进制幂缩放并补偿 QR 投影乘积。SVG 标题中的回车通过字符引用保留，XML 解析后仍可区分 CR、LF、CRLF。
- 正半径区间若端点舍入到中心，或非退化对数区间取指数后两端重合，则明确报错，不返回虚假零宽度。只请求 `tau_reml` 或 `random_reml` 不构造区间。

## 0.2.4 数值正确性修复

0.2.3 及更早版本的回归预测可能因协变量原点平移发生浮点抵消，错误改变区间甚至是否包含零；请升级后**重新计算**既有回归预测。0.2.4 在拟合的中心化坐标内计算预测均值，并通过 QR 协方差因子的平方范数计算不确定性；公开系数及协方差仍使用原始单位，JSON 字段不变。另修复相关协变量下系数协方差回变换的抵消风险。新增可复现反例、仿射不变性、独立 SVD/似然对照与四后端回归，见 [建模验证](docs/modeling.md)。这些检查仅覆盖列明用例，不是赛事官方通过或零缺陷保证。

二分类对数比先精确计算交叉乘积之差，减少近等风险相减导致的精度损失。JSON 两版协议按十进制原文验证整数，拒绝非零数下溢为零。`Pool.weights`、`Regression.coefficients` 和 `Regression.covariance` 是兼容旧接口的独立快照；写入快照不改变方法返回值、预测或 JSON。

## 环境与安装

本版源码与 CI 配置固定 `moonc 1.0.0-rc3+59b6157b9`、`moon 0.1.20261218`、`moonrun 0.1.20261218`。旧版 `moonc 0.10.22+124d61d05`（moon/moonrun `0.1.20261119`）只用于兼容性复测。CI 在每个目标任务开始时逐项检查三者版本，任一不符即失败。Linux/macOS 可使用官方安装器安装固定编译器构建：

```sh
curl -fsSL https://cli.moonbitlang.com/install/unix.sh -o /tmp/install-moon.sh
bash /tmp/install-moon.sh 1.0.0-rc3+59b6157b9
export PATH="$HOME/.moon/bin:$PATH"
# 在本项目源码根目录验证
python tools/check_toolchain.py
```

核心库和四个示例支持 wasm-gc、wasm、JS、native，批处理 stdin/文件适配器需要 Node.js 22+。Python/R 只用于独立开发验证。

本源码的目标版本为 `0.2.9`。发布前可在项目根目录执行 `python tools/verify_readme.py`，它会创建独立工作区，按下列样例从本地源码消费；**只有在 MoonCakes 可查到该版本后**才使用下面的注册表安装命令：

```sh
moon new synthesis-consumer --user example
cd synthesis-consumer
moon add 2200732518gjy/moonsynthesis@0.2.9
```

此处样例仅在测试中调用依赖，在消费包的 `moon.pkg` 中加入测试专用导入：

```moonbit
import { "2200732518gjy/moonsynthesis" @synthesis } for "test"
```

消费包的最小测试文件 `synthesis_test.mbt`：

```moonbit
test "pool independent studies" {
  let studies = [
    @synthesis.study("a", 0.1, 0.02),
    @synthesis.study("b", 0.2, 0.03),
    @synthesis.study("c", 0.5, 0.04),
  ]
  let result = @synthesis.analyze(studies, model=@synthesis.REML)
  assert_eq(result.count, 3)
  assert_true(result.pool.variance() > 0.0)
  println(result.to_json().stringify())
}

test "study-level moderator model" {
  let studies = [
    @synthesis.study("a", 0.0, 1.0),
    @synthesis.study("b", 2.0, 1.0),
    @synthesis.study("c", 4.0, 1.0),
  ]
  let fit = @synthesis.meta_regression(studies, [[0.0], [1.0], [2.0]], ["dose"])
  assert_eq(fit.residual_df(), 1)
  assert_true((fit.coefficients()[1].estimate - 2.0).abs() < 1.0e-9)
  assert_true((fit.predict([1.0]).estimate - 2.0).abs() < 1.0e-9)
}
```

执行 `moon test --target wasm-gc --deny-warn`。公开包安装及运行无须 GitHub 凭据或 MoonCakes token。

## 从源码快速运行

```sh
git clone https://github.com/2200732518gjy/moonsynthesis.git
cd moonsynthesis
# 仅在对应 tag 发布后执行；若已有本地候选源码，从下面的 moon run 开始
git checkout v0.2.9
moon run examples/quickstart --target wasm-gc
moon run examples/sensitivity --target wasm-gc
moon run examples/binary --target wasm-gc
moon run examples/modeling --target wasm-gc
moon build --target js --release --deny-warn
node tools/synthesis.mjs examples/request.json
```

最后一个命令返回一份 JSON。`results.summary.pool.estimate` 约为 `0.3601137463`，`tau2` 约为 `0.0579425008`，另含其余六种输出。也可用 `node tools/synthesis.mjs < examples/request.json` 从 stdin 读取。只有省略文件参数才读取 stdin；显式传入空字符串会立即报错并退出 2，不会读取管道。适配器只读指定文件或 stdin，结果写 stdout；请求不能选择输出文件路径。解析和统计错误返回 `ok:false`，进程退出码仍为 0；IO、无效 UTF-8、超大输入或未构建等主机错误退出 2 并写 stderr。

## 算法与 API

`study(id, effect, variance, group=...)` 中 `variance` 是方差，不能传标准误；标准误需先平方。`Study` 和 `Pool` 的内部数组受保护，`weights()` 返回副本。

| 入口 | 实现与解释 |
| --- | --- |
| `fixed` / `random_dl` / `random_pm` / `random_reml` | 固定逆方差、非负 DL、PM 的 Q(tau²)=k-1、REML 得分括根 |
| `meta_regression` / `Regression::predict` | 带截距的研究层多协变量 REML 模型、系数协方差、区间和指定协变量预测 |
| `analyze` | 默认 PM + `ModifiedHK`；可指定 `model=DL`、`inference=Normal`、`alpha=0.05` |
| `heterogeneity` | 固定权重 Cochran Q、df、I² 比例、H²；Q=0 时 I²=0、H²=0 |
| `mean_difference` / `hedges_g` | 独立连续两组；Hedges J=1-3/(4df-1)，方差 N/(nt·nc)+g²/[2(N-3.94)] |
| `log_odds_ratio` / `log_risk_ratio` | 独立二分类两组；默认零单元报错，显式 `correction=HalfIfZero` 才加半 |
| `leave_one_out` / `cumulative` | 每个子集都重新拟合 tau²；累积顺序就是输入顺序，不自动按日期排序 |
| `subgroups` | 每组重新拟合；组间 Q 直接计算各组固定效应均值的逆方差加权离差平方和，不输出交互 p 值 |
| `summarize_studies` | 研究正态区间、归一化权重、按 sqrt(v+tau²) 标准化的描述性残差 |
| `render_csv` / `render_forest` | CSV 固定十列，SVG 使用输入的加性效应尺度 |
| `exponentiate_interval` | 调用者显式把 log 尺度区间转为比值，拒绝溢出/下溢 |

固定模型必须使用 `Normal`。普通区间为 z×sqrt(合并方差)；保守修正 HKSJ 为 t(k-1)×sqrt(合并方差×max(1,Q残差/(k-1)))，并非未经修正的 HKSJ。随机模型且 k>=3 时，预测区间使用 t(k-2)×sqrt(tau²+已选区间方法的标准误²)，这是常规近似，并非覆盖率保证。固定模型或 k=2 时 `prediction` 为 None，派生 JSON 会省略该字段。研究自己的区间始终使用采样方差与正态分位数。I² 是 0..1 比例；Q 没有 p 值。

两组连续数据要求各 n 为 2..100000000、SD 非负；合成方差须正。二分类要求 0<=events<=total<=100000000 且 total>=1；双方同时零事件或同时全事件一律拒绝。加半仅在任一单元为零时对四个单元都加 0.5，因此两组总数各加 1；这个策略并不声称消除稀有事件偏差。

## JSON 协议 v1

```json
{"version":1,"model":"pm","inference":"modified-hk","alpha":0.05,"outputs":["summary","studies"],"studies":[{"id":"a","effect":0.1,"variance":0.02},{"id":"b","effect":0.2,"variance":0.03}]}
```

`version` 必填且为 1；`model` 为 `fixed|dl|pm|reml`，默认 pm；`inference` 为 `normal|modified-hk`，默认随机模型 modified-hk、固定模型 normal。输出可选 `summary|studies|leave-one-out|cumulative|subgroups|csv|svg`，默认 summary，重复值和未知字段均拒绝。

每条研究默认 `kind:"direct"`，字段为 `id,effect,variance,group?`。`kind:"md"` 或 `"hedges-g"` 使用 `treatment,control` 两个对象，各含 `n,mean,sd`；`kind:"log-or"` 或 `"log-rr"` 两个对象各含 `events,total`，还可显式指定 `correction:"none"|"half-if-zero"`。同一请求不得混合 kind。`group` 默认空串，做亚组分析时所有标签必须非空，每组至少两项，至少两个组。直接库调用者自行确保量纲一致。

成功返回 `{"ok":true,"version":1,"results":{...}}`；失败为 `{"ok":false,"version":1,"error":{"code":"invalid_input","message":"..."}}`。一次输出失败则整份请求失败，不返回不完整的成功结果。详见 [协议与安全](docs/protocol-security.md)。

## REML 与研究层协变量回归

`analyze(..., model=REML)` / `tau_reml` / `random_reml` 提供截距模型；它们也可用于原有留一、累积、亚组、CSV/SVG 工作流。
`meta_regression(studies, moderators, names, inference~, alpha~)` 始终包含截距，以 REML 估计残余 tau²；
返回 `Regression`，可调用 `coefficients()`、`tau2()`、`residual_df()`、`predict(row)` 或 `to_json()`。
协变量按研究输入顺序逐行对应，名称不含截距，分类变量由调用者显式哑变量编码。

```sh
moon run examples/modeling --target wasm-gc
moon build --target js --release --deny-warn
node tools/synthesis.mjs examples/regression-request.json
```

JSON v2 与 v1 并存，v2 只支持 REML 回归，默认保守 modified-HK；最小请求如下：

```json
{"version":2,"model":"reml","inference":"normal","names":["dose"],"moderators":[[0],[1],[2]],"predict":[[1]],"studies":[{"id":"a","effect":0,"variance":1},{"id":"b","effect":2,"variance":1},{"id":"c","effect":4,"variance":1}]}
```

成功返回 `version:2`，`results.regression` 包含系数、协方差、tau²、残差自由度、迭代次数；
`results.predictions` 包含均值、SE、置信区间和新独立研究真实效应的近似预测区间。
`residual_heterogeneity_q` 是 tau²=0 下的残差 QE；`residual_q` 是拟合 tau² 下的加权残差平方和。
公共错误信封继续使用 v1 `{ok:false,version:1,error:...}`；非法输入不返回部分模型。
所有研究 kind、alpha、JSON/UTF-8 限制沿用 v1；不接受 `outputs`，全部指定预测成功才返回。

最多 8 个数值协变量、始终有截距，共 p=1+协变量数；要求 k>p、设计满秩。
QR 二次正交化和中心/尺度变换避免直接解正规方程；常量、秩亏和数值近共线设计报错。
REML 从零开始按对数网格粗搜，利用曲率界细分可能隐藏变号的区间，二分求根并比较受限似然，迭代失败明确报错；不声称一般病态似然的全局最优保证。
Normal 使用 z，ModifiedHK 的协方差倍率为 max(1,Q/(k-p))，使用 t(k-p)，不是未经修正的 HKSJ。
预测均值使用 x'β 和 x'Cov(β)x；新真实效应预测加 tau²，以 t(k-p-1) 近似，k-p<=1 时不返回预测区间。
这不是个体结局预测，也不包含对 tau² 估计误差的完整建模；外推和研究层相关不证明个体因果关系。

公开 BCG 13 项研究从原始事件数进入 log-RR 转换，与实际运行的 R/metafor 4.8-0 对比三种模型、两种推断，共 6 拟合。
例：纬度模型 tau²=0.076347963955（metafor 同精度），截距=0.251468210007，纬度系数=-0.029101725012。
固定种子 SciPy 似然优化另做 135 次数值拟合，含多协变量、零异质性和不同量级；12 类非法请求验证原子失败。
公开数据来源、独立许可证、重建脚本及误差定义见 [公开数据基准](fixtures/metafor-bcg/README.md)。

## 边界与数值限制

- 每次基本拟合 2..512 项，研究 ID 唯一且非空；ID/组名各不超过 256 个 UTF-16 单元。留一法要求 3..64 项，累积最多 128 项。亚组要求至少 4 项。
- alpha 在 [0.0001,0.5]，效应有限、方差有限且正。正态分位数在 [0,4] 以正项级数求中心概率并二分反解；Student t 使用 Lanczos、正则 beta 连分式与二分。差分检查容差写在验证脚本中，不是任意极端输入的精度保证。
- 使用缩放权重减少 1/v 溢出，但极端动态范围、中间量溢出、合并方差下溢和无法表示的区间都会报错；不承诺处理所有有限 Double 的组合。
- 请求最大 1048576 个 UTF-16 单元、嵌套深度 16，重复 JSON 键拒绝；Node 入口更严格限制为 1048576 字节并要求有效 UTF-8。
- CSV 使用 CRLF、全字段引号及双引号转义；危险文本前缀和原有首位单引号前均再加一个单引号，避免标签碰撞；原始标识请读取 JSON。
- SVG 只含静态图形和转义文本，禁用 XML 非法控制字符；研究行统一加序号，按序号和字符估算宽度，过宽的研究名显示为 Study 加序号。行标签限定在绘图区左侧，过长的图标题以省略号标记缩略。图的 `<title>` 保留完整图标题，行的 `<title>` 可还原完整 ID 和组名。长图不分页。
- 不支持相关研究、多结局/网络 Meta、出版偏倚诊断、个体层因果推断、序贯检验或研究检索；不输出医疗、政策或业务决策建议。

## 检查与独立验证

```sh
moon info
moon fmt --check
moon check --target wasm-gc --deny-warn
moon test --target wasm-gc --deny-warn
moon build --target wasm-gc --deny-warn
moon build --target js --release --deny-warn
python tools/verify_readme.py
python tools/verify_workflows.py
python -m pip install -r tools/oracle-requirements.txt
python tools/verify_oracle.py
python tools/verify_modeling.py
python tools/verify_regression_stability.py
```

把 wasm-gc 换为 wasm、js、native 可检查其它后端。native 测试/构建需要 C 工具链。本版 CI 配置在 Linux 对四个后端执行严格检查、构建、测试和四个示例；另执行 REML/回归公开数据及独立优化对照、JS 协议回归、固定种子独立数值差分和格式检查。差分脚本检查 228 次拟合：36 组直接效应×5 个模型/区间组合，以及 12 组×4 种摘要转换。DL/效应转换参考 statsmodels 0.14.5，PM 参考 SciPy 独立括区间求根，正态/t 区间参考 SciPy 分布；不把参考库自身边界行为当作数学真值。见 [验证说明](docs/verification.md)。

## 结构、许可与来源

根目录 `.mbt` 是实际统计、协议和报告引擎；`cmd/protocol` 是可移植入口；`tools/synthesis.mjs` 仅负责 Node IO；`examples` 是四种下游工作流；[架构](docs/architecture.md) 说明数据流。

本项目的原创代码采用 [MIT](LICENSE)；`fixtures/metafor-bcg` 的公开数据与派生基准独立按 GPL-2.0-or-later 分发，见其 README/COPYING。运行依赖 MoonBit core；成熟统计公式和参考实现仅用于设计/验证，不捆绑第三方统计实现源码。来源、参考约定差异与 AI 使用披露见 [ATTRIBUTION.md](ATTRIBUTION.md)；Apache-2.0 第三方系数表的许可和归属见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) 与 [LICENSE-APACHE-2.0](LICENSE-APACHE-2.0)。查重记录见 [语义边界](docs/competition/duplicate-check.md)。[CHANGELOG.md](CHANGELOG.md) 记录各版本变化。AI 参与了选题研究、代码、文档和测试编写；正确性依赖可复现验证，仍可能存在未覆盖问题。
