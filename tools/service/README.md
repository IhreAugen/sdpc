# sdpc 调用服务

其他设备通过浏览器或 Python 客户端提交任务，由 Mac 服务端计算。客户端无需 Rust、WSL、BLAS 或高精度库。服务端一次只计算一个任务，默认最多排队 4 个，线程不超过 4，单任务总看门狗为 900 秒。看门狗覆盖 LXZ 的准备、求解与核验全过程，超时保留已有文件，不代表数值失败或不可行证明。

本模块复用原求解器与 LXZ 核验工具，未改变数学模型、精度或验收容差。普通 conic JSON 的设置和输入原文直接保存；MPFR 系数仍使用十进制字符串。

## Mac 服务端

下载 `sdpc-server-macos-arm64.zip` 并解压，要求 Apple Silicon Mac 和 Python 3.11 或更新版本。已在 macOS 26.4 / Python 3.13 验证，未宣称支持所有旧 macOS。包内包含已验证的求解器、LXZ 预编译辅助程序、mpmath 和源码，不需要安装 Rust 或重新编译。

双击 `启动本机服务.command` 后访问 `http://127.0.0.1:8765`。首次启动在 `state/token.txt` 生成访问令牌，网页输入该令牌。令牌及任务数据不包含在发布包中。

要让可信局域网内的其他设备连接，在解压目录运行：

```sh
./启动局域网服务.command
```

然后在另一设备浏览器访问 `http://MAC的局域网IP:8765`，输入同一令牌、选择 JSON 或 LXZ 文件后提交。该模式使用 HTTP，适用于可信局域网；跨网络可通过 SSH 隧道连接本机端口。启动脚本不会配置公网转发、防火墙或开机自启动。Mac 需保持运行，任务使用 Mac 的处理器和内存。

关闭终端或按 Ctrl-C 停止服务；运行中进程及独立会话中的 LXZ 辅助进程会被停止。重启时未完成任务标为 interrupted，不静默重跑；已完成数据继续保留。所有持有令牌的客户端共享同一任务空间，本版是个人研究服务，不是多用户隔离平台。

从源码启动（已有求解器及 LXZ 构建环境时）：

```sh
python3 tools/service/server.py --binary /absolute/path/to/sdpx --jobs ./sdpc-jobs --token-file ./sdpc-token.txt
```

## 跨平台 Python 客户端

客户端只需 Python 3.8 或更新版本和 `client.py`，也可直接使用浏览器而不安装 Python。Windows 使用 `py` 代替下面的 `python3`。将服务端令牌保存为本地 `token.txt`；客户端直接连接服务地址，不经过系统 Web 代理。

```sh
python3 client.py --url http://MAC的IP:8765 --token-file token.txt health
python3 client.py --url http://MAC的IP:8765 --token-file token.txt submit problem.json --bits 53 --threads 1 --wait
python3 client.py --url http://MAC的IP:8765 --token-file token.txt submit model.lxz --kind lxz --bits 256 --tolerance 1e-30 --wait
python3 client.py --url http://MAC的IP:8765 --token-file token.txt download JOB_ID result.zip
```

容差由原 JSON 设置或明确的 LXZ 参数决定。LXZ 默认 53 位为 `1e-7`，MPFR 为 `1e-100`，沿用现有适配器默认值；工作精度不保证能达到该容差。上面的 `1e-30` 是显式请求的示例，不是服务端自动放宽。

Python 函数调用：

```python
from client import Client
client = Client("http://MAC的IP:8765", open("token.txt").read())
job = client.submit("problem.json", bits=53)
print(client.status(job["id"]))
# 结束后调用 client.download(job["id"], "result.zip")。
```

## 返回状态

- `state`：queued、running、completed、error、timed_out、interrupted。completed 只表示执行结束并产生原生结果，不保证求解成功。
- `solver_status`：原程序的 Solved、AlmostSolved、NumericalError、MaxIterations 等，原样保留。
- `accepted`：普通 conic JSON 为 null，表示未做独立原模型验收；LXZ 只有既有独立核验及所需证书通过才为 true。失败或超时不会被包装成成功。
- `acceptance_status`：LXZ 的 numerically_verified、exact_verified、numerical_audit_failed 等。

下载 ZIP 包含输入、参数、二进制及输入哈希、原始输出、日志、计时及已产生的 LXZ 重构/证书文件。数值与证书精度遵循 LXZ 原有定义。本版只接受单份 conic JSON 或 LXZSDP 1 文件，不接收目录上传或任意脚本执行。

协议：Bearer 令牌认证；`GET /v1/health`、`POST /v1/jobs`、`GET /v1/jobs/ID`、`GET /v1/jobs/ID/archive`。提交体为 `{"kind":"conic","input_text":"文件原文","bits":53,"threads":1}`；LXZ 可增加字符串 tolerance 和 lower/upper bound。上传上限 128 MiB，队列满返回 429，精度不支持返回 400。

## 实测与限制

本机端到端检查覆盖真实 Float64/MPFR256、严格证书、认证、串行排队、失败保留、ZIP 下载、拒绝不支持的精度和跨进程会话清理。未做真实第二设备、Windows 原生程序或公网部署验证。17759 与 test2 的既有 Float64 数值失败仍然存在；调用层不会将它们变成已验收结果。

```sh
python3 tools/service/test_service.py --binary /absolute/path/to/sdpx --work NEW_TEST_DIRECTORY
```
