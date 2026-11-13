# 第三方依赖说明

Algorithm 自有代码按 [MIT](LICENSE) 发布。当前仅依赖标准库和 Boost，不依赖 Qt 或 OpenMP。编译器运行库和 Boost 仍适用各自许可；本仓库不附带它们的 SDK 或二进制。

- Boost.CircularBuffer 1.88：公共墙钟历史使用其头文件，遵循上游 Boost Software License 1.0；源码依赖含 LICENSE_1_0.txt，保留其许可及版权声明。CMake 优先复用已有目标或安装包，回退归档按 SHA256 固定。
- 上游自有模块使用 MIT，需保留各自 LICENSE：无其他项目模块。

迁移到 FamilyCore 的并行族算法由该库声明 OpenMP 依赖。应用若另行使用 Qt 等库，其分发义务由实际交付内容决定，不因 Algorithm 的 MIT 许可而改变。
