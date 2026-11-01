# sdpc 当前研究快照：2026-11-01

仓库：`IhreAugen/sdpc`（私有）。项目名与原 SDPX.rs 区分，内部 Rust 包名和 CLI 保持现有接口。

本包是基于 SDPX v0.9.4 的当前源码快照，包含 LXZ 精确预处理、独立核验工具和已保留的局部修复。它用于继续研究与复现，不是宣布两个大型 Float64 问题已经解决的新稳定版。

## 入口与构建

- [主说明](README.md)：数学问题、CLI、Rust API、C ABI、依赖和许可证。
- [架构](docs/ARCHITECTURE.md)、[当前计划](REVIEW_AND_PLAN.md)、[实验日志](docs/JOURNAL.md)。
- [LXZ 工具](tools/lxz/README.md)：有理数消元、公共核、精确面约化、重构与独立验收。
- [文件清单](SOURCE_MANIFEST.json) 和 [逐文件校验值](SHA256SUMS)。

依赖 Rust 1.85 或更新版本、原生 C/C++ 构建工具及 GMP/MPFR 构建依赖、BLAS/LAPACK。依赖未随包 vendor；新机器先按主说明安装依赖并执行 `cargo fetch --locked`，缓存齐全后可离线构建。

```sh
# macOS：在包的根目录执行。
cargo build --locked --offline --release -p sdpx-solver --bin sdpx --features sdp-accelerate,faer-sparse
target/release/sdpx --help
target/release/sdpx problem.json --precision 53 --threads 4 --output solution.json
target/release/sdpx problem.json --precision 256 --threads 4 --output solution-mpfr.json
```

普通 Linux 使用主说明中的 OpenBLAS 配置。CLI 默认支持 53、128、256、512、768、1024 位；一次求解保持所选精度。不能用“支持的位数”代替实际误差或严格证书。

LXZ 工具需要 Python 3、mpmath、C++20 和 GMP（Homebrew GMP 可自动识别，也可设置 `GMP_PREFIX`）。

```sh
python3 tools/lxz/build.py
python3 tools/lxz/lxz.py run MODEL.lxz NEW_OUTPUT_DIRECTORY --binary "$PWD/target/release/sdpx" --bits 53 --tolerance 1e-7 --threads 4
```

独立核验遵循工具说明；`AlmostSolved`、超时和失败核验不会被当作通过。完全复现大型对照还需原始 LXZ 模型、对应准备产物与相同设置；本代码包未携带这些大型研究数据。

## 本快照已保留的修改

1. LXZ 的精确坐标消元、PSD 零行列关系、公共核及带证明的面约化；保留原模型、目标常数和重构映射。
2. KKT/Schur 存储与工作区的局部优化，包括既有批量右端与可复用计算路径。
3. 正则化尺度只读取当前 KKT 维度，避免旧多右端工作区尾部污染。
4. Faer 返回成功时仍检查数值因子有限性，拒绝含非有限数的因子。
5. Float64 接受最终步长前检查实际舍入与 svec 转换后的 PSD 松弛矩阵；必要时沿原方向回退步长。

完整 HSD 方向精化、相关 GMRES 试验、相对重试下限及换基试验均未合入本快照主求解器。数学模型、精度与最终验收门槛未因发布而调整。

## 已验证结果与当前失败

下表记录上一轮已经实际完成的验证；打包本身没有重新运行大型求解或全测试套件。

| 样本/检查 | 结果与范围 |
|---|---|
| 正常 Float64 对照 | Solved，7 次迭代，原坐标独立核验通过；修复前后点完全相同。干净 ABBA 的 native 中位数 0.0458092 → 0.0464337 秒。 |
| 5007 MPFR256 对照 | Solved，61 次迭代，原坐标 1e-30 独立核验通过；点完全相同。ABBA 中位数 7.16175 → 7.08153 秒，约百分之一波动不宣称算法提速。 |
| 17759 Float64，默认路径 | 修复前后均 NumericalError / 6 次迭代，原坐标核验未通过。单次配对耗时 3.28301 → 3.26948 秒，只是失败持续时间。 |
| test2 Float64，默认路径 | 修复前后均 NumericalError / 22 次迭代，原坐标核验未通过。单次配对耗时 222.305 → 218.443 秒，只是失败持续时间。 |
| test2 特定 PSD 失败现场回放 | 在双方相同的实验重试设置下，步长修复让 NumericalError / 26 变为 InsufficientProgress / 29；保存的最佳点相同，仍未通过验收。该实验重试设置不属于主程序默认值。 |

此前 17759 的 MPFR256 已有原坐标独立核验通过结果；2593 和 5007 的指定 lambda=1 有理模型已有小于 1e-100 的严格目标值区间。它们均是指定模型和参数点的结果，不是对所有数据、物理模型或 Float64 收敛的保证。

当前主要限制：完整 Newton 方向误差妨碍残差下降；17759 坐标尺度与恢复误差放大；test2 后期 PSD 边界舍入与对偶残差停滞。单独增加校正次数、正则化或回退步长尚未解决这两个 Float64 问题。

## 证据与复现边界

[紧凑实验记录](docs/snapshot-evidence/2026-11-01/)保留原始对照 JSON、计时、失败点的独立核验结果和有限精确证据。记录中的原始绝对路径是当时运行标识，可能指向本机保留的大型数据；本包没有将这些路径描述成可在其他机器直接使用的输入。

- [大样本失败对照](docs/snapshot-evidence/2026-11-01/formal-failure-comparison.json)。
- [Float64 正常回归](docs/snapshot-evidence/2026-11-01/formal-success-f64-clean.json)、[MPFR256 正常回归](docs/snapshot-evidence/2026-11-01/formal-success-comparison.json)。
- [实际接受步的残差传播](docs/snapshot-evidence/2026-11-01/directions/floor-test2-augmented/dual-propagation-audit.json)。
- [捕获 PSD 矩阵的精确负行列式](docs/snapshot-evidence/2026-11-01/directions/floor-test2-augmented/native-psd-negative-determinant.json)。
- [被拒绝的不可行候选证书](docs/snapshot-evidence/2026-11-01/runs/full10-floor17759/exact-farkas-rejection.json)。

80/110 位 mpmath 核验属于独立数值证据。整数 Bareiss 行列式符号和有理区间符号属于有限精确计算。两者均不构成一般收敛定理。NumPy 在本机与求解器共用 Accelerate，未被当作独立分解后端。

本机仅 24 GiB 内存；test2 完整五组方程的单份稠密 Float64 矩阵约需 37.38 GiB，相关全规模稠密独立分解对照未执行。已有失败没有被归因为内存不足。

## 包的身份与校验

源码来自 `yongjunx23-del/SDPX.rs` 的 v0.9.4 后工作树，完整基提交与文件 SHA-256 见清单。原始许可证、NOTICE、Clarabel/SDPB/LAPACK 等来源记录全部保留。软件包版本号仍为 0.9.4，本包另以日期标识研究快照。

```sh
shasum -a 256 -c SHA256SUMS
```

核心源文件与已验证 release 二进制的冻结源码一致。该历史二进制 SHA-256 为 `77e52e20c51bb5c91ff13764b955d5d25c351fe0d689077151f9c26cf7be7469`；本源码包不包含它，也不声称在不同工具链上会生成相同比特的二进制。

排除项：Git 内部数据、编译产物、缓存、原始大型 LXZ 研究数据、机器凭据、未合入的实验求解器。全部原始实验与失败记录继续保留在原工作目录中。
