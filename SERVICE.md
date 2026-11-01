# sdpc 远程调用包（2026-11-02）

- [Mac Apple Silicon 服务端 ZIP（约 12.9 MiB）](dist/sdpc-server-macos-arm64.zip)：已含求解器、LXZ 辅助程序和 mpmath；需要 Python 3.11+，不需要 Rust 或 WSL。
- [跨平台 Python 客户端 ZIP](dist/sdpc-client.zip)：需要 Python 3.8+；也可直接通过浏览器使用，无需客户端安装。
- [使用说明与接口](tools/service/README.md)。
- [Mac 服务端 SHA-256](dist/sdpc-server-macos-arm64.zip.sha256)、[客户端 SHA-256](dist/sdpc-client.zip.sha256)。
- [真实端到端验证记录](docs/service-evidence/e2e-relocated.json)。

已验证同机 HTTP 提交、排队、求解、独立验收和下载；解压到带空格的新目录后再次通过。服务端只链接系统运行库，LXZ 辅助程序静态链接 GMP。Float64 小模型通过独立核验，MPFR256 取得精确证书；MaxIterations 原样保留。没有真实 Windows、第二台设备连通性或公网部署验证。

完整原始记录保留在本机。根目录原有 SOURCE_MANIFEST.json 与 SHA256SUMS 描述 2026-11-01 源码快照；新服务包有自己的 BUILD.json 与 SHA256SUMS。原有 17759/test2 Float64 数值失败仍未解决，封装不会提升其验收状态。
