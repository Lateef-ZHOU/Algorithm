# Algorithm

2026-11-13 用户定：通道规格的距离门数量与频点数量分别命名为 `rangeGateCount`、`frequencyBinCount`，取代 `rows`、`columns`。同步规格使用方，数值与数据布局不变；通用二维传输对象和 SpectrumLike 的行列接口保持。

2026-11-13 用户定：把 TaskCore 已有的 `DAQChannelSpec` 下沉到算法库，与 `SpectrumLike` 同处一份契约头。通道规格为空类型，仅包含静态名称、尺寸、距离/频率轴、激光波长和零风速参考，不含帧数据。尺寸必须为编译期正整数且能容纳 double 数组，其他参数必须可常量求值；不额外改变硬件参数的数值判据。

新增 `Spectrum<Spec>`：继承规格的静态常量，持有 `std::array<double, rangeGateCount * frequencyBinCount>`，距离门逐行、频点逐列；通过只读 row 视图接入 SpectrumLike。complete 只表示数组形状完整，不代表网络凑帧已完成；凑帧仍由 Collector 负责。大型谱应在堆上原地构造，避免大数组临时对象占用线程栈。

`RadialWind::Calc` 对静态谱默认使用规格的波长和参考频率，显式参数入口保留，计算公式、顺序和阈值不变。本轮先建立算法层结构，TaskCore 复用下沉后的规格契约；现有 DAQChannel 的传输容器与 Qt 登记仍保留，尚未批量改为固定数组。后续迁移时须同时处理大数组的构造位置和传输边界。

后续待办（2026-11-13 用户定）：采集卡搭配的激光器不能由型号长期写死，波长及必要的标定参数之后改为官邸持有、计算时交入；本轮沿用既有静态值，不增加 UI 设置或配置缓存。动态参数的持有位置、修改时机与保存元数据需届时统一。径向风及风廓线类型仍另行整理。

本轮验证：MSVC Release /W4 /WX 与公开头独立编译通过，无编译警告；Algorithm 3/3、配套 TaskCore 5/5（含界面冒烟）通过。新增规格无实例状态、参数编译期可用、零/负尺寸与数组尺寸溢出拒绝断言，以及固定数组容量、零初始化、无逐帧规格存储、默认静态换算与显式辅助参数结果一致性检查。未推送。

2026-11-13 用户定：新增纯标准库 `SpectrumLike` 读取契约，`RadialWind::Calc` 改为受概念约束的模板，不再绑定 `LinearArray2D<double>` 或 vector。契约要求行列尺寸、两轴坐标、完整性与轴有效性判断，以及可借用为 `span<const double>` 的谱行；支持实例配置和静态规格。行仍为距离门、列仍为频点，拟合、风速换算、CNR 公式、无效输入返回和 OpenMP 并行保持。

concept 检查接口，不替代运行期数据一致性与生命周期契约：调用期间底层存储必须有效且不被修改，const 读取须支持并行，视图不保活数据。现有 `LinearArray2D<double>` 继续承担传输，Qt 元类型/QML 登记留在原边界；径向风产物和风廓线本轮不调整。

验证新增固定 array、借用 span 和现有 vector 存储的逐值一致性、不同门峰位与 CNR 数值、行视图地址及输入不改写检查；编译期拒绝裸容器、float 谱、缺少读取/校验接口及错误尺寸类型。专项目标只链接 OpenMP，不链接 Qt。

本轮结果：MSVC Release /W4 /WX 构建与公开头独立编译通过，无编译警告；Algorithm 3/3、使用本地 Algorithm 的 TaskCore 5/5（含处理、保存和界面冒烟）通过。未修改下游源码与远端固定版本，未推送。

2026-11-13 用户定：SiteCalibration::estimateFromSamples 补 noexcept，显式包含直接使用的 Matrix.h。删除提前构造再逐项赋值的 Estimate res；偏差判据以局部 const bool 保存，Roff 按该判据选择候选或单位阵，返回处一次构造完整 Estimate。标定算法、投影判据、阈值及最终二次投影不变。

残差口径：residualDeg 使用二次投影前的 Rbase/Roff 计算，不在最终 fromApprox 后重算；它不保证等于使用返回旋转重新计算的残差。说明与成员注释同步。验证：MSVC Release /W4 /WX 增量构建和公开头独立编译通过，无编译警告；新增 noexcept 接口断言，Algorithm 2/2、使用本地 Algorithm 的 TaskCore 相关测试 2/2 通过，保留多轴标定、单轴退化及失败分支回归。未推送。

2026-11-13 用户定：Mat3 新增返回 `std::optional<Mat3>` 的标量除法，标记 constexpr/noexcept；与 Vec3 一致，有限除数绝对值小于 1e-12 时返回 nullopt，正负边界可除，沿用有限输入及结果契约。SiteCalibration 先构造完整余因子矩阵，再整体除以 scale，通过后相加；删除以第一行除法结果代替整块判断的写法。逐元素除法、标定算法、投影判据、阈值和最终二次投影保持。

本轮验证：Windows / MSVC Release /W4 /WX 增量构建、公开头独立编译通过，无编译警告；Algorithm 2/2、使用本地 Algorithm 的 TaskCore 模块冒烟及 GMB 收集器测试 2/2 通过。新增矩阵除法的返回类型、常量求值、noexcept、正负除数、正负零、阈值内外及边界检查，保留多轴标定、单轴退化和失败分支回归。未推送。

2026-11-13 用户定：SiteCalibration 输入改为 `const std::span<const Sample>&`，直接借用各样本的 measured/gimbal，删除 Rm/Rg 数组副本及本头的 Qt 容器依赖。视图不保活也不留存，调用期间底层存储须有效且不被改写。结果改为 `std::optional<Estimate>`，删除 ok；样本少于三个或地基投影未通过原判据时返回 nullopt，偏差退回单位阵仍返回结果并令 offsetResolved=false。

外积与补秩、投影判据、阈值、残差计算及最终两次 fromApprox 调用保持。注释不再将 offsetResolved 等同于激励充分，也不将低残差单独视为可信证明；纠正补秩说明和当前仅测试调用的现状。

本轮验证：Windows / MSVC Release /W4 /WX 增量构建、公开头独立编译通过，无编译警告；Algorithm 2/2、使用本地 Algorithm 的 TaskCore 模块冒烟与 GMB 收集器测试 2/2 通过。覆盖接口类型、array/vector 借用、多轴求解、单轴单位阵退化、0/1/2 个样本及地基求和退化失败。未推送。

2026-11-13 用户定：GimbalModel 显式默认化复制构造、复制赋值、移动构造和移动赋值，移动操作标记 noexcept，避免 protected 析构声明抑制隐式移动、导致关节数组被复制。复制保持独立存储，移动转交存储；移出对象仅用于析构或重新赋值，恢复前不读取角度、不做正解或距离计算。具体模型整体赋值及禁止经基类引用/指针改写子对象的契约不变。WorldModel 反解以 std::clamp 钳制 sin 值，有限输入契约、公式、阈值和极点代表解保持。

本轮验证：Windows / MSVC Release 增量构建与公开头独立编译通过，无编译警告；Algorithm 2/2、TaskCore 模块冒烟与 GMB 收集器测试 2/2 通过。针对两个具体模型检查 noexcept 移动，并通过关节地址验证移动构造、移动赋值确实转移存储，同时验证复制独立与移出对象重新赋值后恢复；保留普通姿态及极点回归。未推送。

2026-11-13 用户定：WorldModel 的固定轴向集中为私有静态常量，构造与反解换基共用；换基函数改为静态，删除反解中仅为读取轴向而创建的临时 WorldModel。axis 收为 protected，只供派生模型读取。Joint 的构造与读值、模型角度读口及换基补齐适用的 constexpr/noexcept；正向合成和关节容器移动构造补 noexcept。窗口外归一化仍为运行期计算，具体模型构造及反解返回值涉及容器分配，不标 noexcept。

纠正窗口偏置不持久保存、关节角窗口不是设备行程、通用关节链不要求轴间正交等注释。整体赋值使用具体模型，不经 GimbalModel 引用或指针改写基类子对象；distance 要求同型实例保持一致的轴数、轴序和轴向，不增加运行期检查。反解公式、换基乘法顺序、阈值和极点代表解保持。

本轮验证：Windows / MSVC Release 增量构建及公开头独立编译通过，无编译警告；Algorithm 2/2、TaskCore 模块冒烟与 GMB 收集器测试 2/2 通过。编译期检查 axis 的访问边界、只读返回类型、常量关节构造及 noexcept；保留普通姿态、极点带内外、双轴反解和标定回归。未推送。

2026-11-13 用户定：新增 GimbalModelLike，要求公开继承 GimbalModel，并提供接受 const SO3&、精确返回自身类型的静态 fromOrientation。GimbalModel::distance 以此约束同型完整模型，WorldModel/PanTiltModel 定义完成后用 static_assert 检查。concept 只检查接口，不证明反解存在、唯一或与正解互逆；公式、阈值、极点和双轴忽略翻滚的行为不变。型号标签模板不属于位形模型，不套用该约束。

本轮验证：MSVC Release 增量构建与公开头独立编译通过，无编译警告；Algorithm 2/2、TaskCore 模块冒烟与 GMB 收集器测试 2/2 通过。编译期验证拒绝缺反解、错返回类型、继承父类反解、无继承及私有继承的类型，同时确认 distance 入口拒绝这些类型；保留普通姿态和极点回归。未推送。

2026-11-13 用户定：三角反解直接由 WorldModel::fromOrientation 返回 WorldModel，专用换基逻辑与极点阈值收为 WorldModel 私有实现；删除 GimbalModel 的 intrinsicXYZ 及三轴反解假设。PanTiltModel 因前两根关节轴与 WorldModel 一致，复用其反解并取方位、高度，仍忽略翻滚。公式、运算顺序、kPoleCos=1.7453284e-3 和极点带内第三角归零的代表解不变。SO3 新增返回 SO3 的 constexpr/noexcept Identity，正向合成显式以它初始化，不改变默认构造。

本轮验证：Windows / MSVC Release 增量构建、公开头独立编译通过，无编译警告；Algorithm 2/2、使用本地 Algorithm 的 TaskCore 5/5（含界面冒烟）通过。覆盖单位旋转的返回类型、常量求值、普通姿态、南北极点、极点带内外及双轴复用结果；未推送。

2026-11-13 用户定：在 GimbalModel.h 的 Wrap360 后提取 AngularDistance，返回 [0, 180] 度的最短无向角距离；GimbalModel::distance 复用它并继续取各关节距离的最大值。不引入角度类型，保留原公式与行为。Windows / MSVC Release 增量构建、公开头独立编译及 Algorithm CTest 2/2（含模块冒烟）通过，无编译警告；未推送。

2026-11-12 用户定：GimbalModel 私有继承 std::vector<Joint>，删除 joints_ 成员，关节存储与遍历直接使用基类。对外仍只提供 axis() 只读关节访问，容器转换、写入口和比较不公开；具体位形保留整体赋值，构造参数、正反解、圆周距离和极点阈值不变。清理旧的“不使用私有继承”说明。

本轮验证：Windows / MSVC Release 增量构建、公开头独立编译通过，无编译警告；Algorithm 2/2、使用本地 Algorithm 的 TaskCore 5/5（含界面冒烟）通过。验证覆盖容器接口不可见、关节只读、位形赋值、正反解、跨零距离及 Qt 元类型登记；未推送。

2026-11-12 用户定：角度回绕 `Wrap360` 移至 GimbalModel.h，作为关节进窗与反解共用的头文件内联函数；删除 SO3 原入口，调用与测试直接使用新位置。保留原 fmod 与负角加 360 的公式及 noexcept，SO3 的其他接口、算法、阈值和失败行为不变。

本轮验证：Windows / MSVC Release /W4 /WX 增量构建、公开头独立编译及 Algorithm CTest 2/2（含模块冒烟）通过，无编译警告；补充负角、整圈与关节偏置窗口验证，源码中无 SO3::Wrap360 旧调用。未推送。

2026-11-12 用户定（取代下方 SO3 私有继承约定）：SO3 公开继承 Mat3，删除 `matrix()`；装配模型、标定及测试直接借用只读基类或复制 Mat3 值。Mat3 分量仍只读、整体赋值仍保留；调用方不得通过 Mat3 引用或指针对 SO3 的基类部分整体赋值，旋转之间的赋值使用 SO3，不增加封装或运行期检查。

SO3 的复合与 `inverseRotation()` 继续返回 SO3；引入基类乘法重载，混合矩阵乘法、数乘、加减、转置及通用求逆沿用 Mat3 的返回类型。算法、迭代次数、阈值和失败行为不变。编译期验证覆盖公开转换、分量只读、复合与通用运算返回类型、只读借用和独立值复制；保留装配换基、标定和风场反演回归。

本轮验证：Windows / MSVC Release 增量构建及公开头独立编译通过，无编译警告；Algorithm 2/2、TaskCore 5/5、ChartCore 3/3（含 8 秒界面冒烟）全部通过。下游使用本地 Algorithm，未修改远端固定版本，未推送。

2026-11-12 用户定：Mat3 删除返回 double& 的可写元素入口，仅保留按值只读访问；Vec3 原本只有只读 x/y/z，不增设写口。两者保留整体复制/移动赋值，运算产生新值。WindProfile 的 AᵀA、SiteCalibration 的外积、补秩与朝向求和改用新矩阵构造和矩阵相加，保持各元素累加顺序、除法与求逆阈值、退化和失败行为。SO3 接口本轮不变。

针对性验证覆盖分量不可写、整体可赋值、多轴合成姿态标定、单轴退化和空样本，并保留风廓线反演及缺测、奇异矩阵和极分解迭代回归。

本轮结果：Windows / MSVC Release 增量构建及公开头独立编译通过，构建日志无编译警告；Algorithm 2/2、TaskCore 5/5、ChartCore 3/3（含界面冒烟）通过。下游使用本地 Algorithm 验证，未改远端固定版本，未推送。

2026-11-12 用户定：SO3 改为 private 继承 Mat3，不再隐式转换为基类，也不公开矩阵元素写口或通用求逆。旋转复合保留 `operator*(const SO3&) -> SO3`，旋转求逆仍为 `inverseRotation()`。换基和标定算法的通用线代显式通过 `matrix()` 取得 Mat3 值副本；标定的求和、补秩及行列式判断不属于旋转复合，不把一般矩阵结果包装为 SO3。算法、阈值与 fromApprox 失败行为不变。

验证：Windows / MSVC Release 增量构建、公开头编译通过；Algorithm 2/2、TaskCore 5/5、ChartCore 3/3 测试通过。新增编译期验证：不能转换为 Mat3 指针/引用、不能写元素、matrix 返回值且修改副本不影响原朝向。下游验证使用本地 Algorithm 覆盖，未更新远端固定版本，未推送。

2026-11-12 用户定：合并 SO3 的指数映射入口，仅保留直接返回 SO3 的 `exp`，删除 `expmap`。默认及内部包装构造、逆旋转和旋转复合补齐 `constexpr noexcept`；运行期数学函数补齐 `noexcept`。纠正角度单位、投影迭代退出、近 π 对数退化及重复投影注释；算法、阈值和失败行为保持。公开继承暂不调整，调用方仍须维护旋转矩阵约束；`fromApprox` 不承诺验证正交性或收敛。

本轮验证：Windows / MSVC Release /W4 /WX 增量构建、公开头独立编译和 CTest 2/2 通过，补充 SO3 常量求值、返回类型与 noexcept 断言；保留旋转、近零边界和极分解回归。仅本地整理，未推送。

2026-11-12：SO3::logRotation 用 std::clamp 将余弦值限定在 [-1, 1]，cosA 改为 const，并直接包含 <algorithm>；钳制和旋转计算行为不变。MSVC Release 增量构建、公开头编译及 CTest 2/2 通过。

2026-11-12 用户定：Mat3 增加 constexpr/noexcept 的加减运算；nearestRotation 改用矩阵表达式，仍按元素绝对差之和判断收敛，保留 32 次上限、1e-12 收敛阈值及求逆失败时返回当前矩阵的行为。Vec3 除标量返回 optional<Vec3>，|除数| < 1e-12 返回 nullopt（正负边界均可除），沿用有限数输入契约，不增加 NaN/Inf 检查。expmap、logRotation 归一化和标定余因子归一化改用除法；标定补秩在尺度小于该阈值时跳过，取代原先仅排除零尺度的判据。不新增辅助接口。

本轮验证：MSVC Release /W4 /WX 增量构建、公开头编译与 CTest 2/2 通过。覆盖加减及除法常量求值、noexcept、正负近零边界、旋转对数回代，以及新旧迭代在奇异、非奇异和迭代上限场景的逐项一致性。

2026-11-12 用户定：旋转求逆改名为 `SO3::inverseRotation()`，仍由转置生成 SO3；通用 `Mat3::inverse()` 的 optional 返回、公式和阈值不变。不保留旧名称转发，调用方应使用明确的旋转求逆入口。

本轮改名验证：使用本地配套依赖，MSVC Release 增量构建及 CTest 2/2 通过。

2026-11-12 用户定（常量求值与输入契约）：Vec3/Mat3 要求调用方提供有限的分量和标量，并保证中间运算及结果不溢出为非有限数；下标必须在 [0, 3) 内。本层不新增 NaN/Inf 检查。inverse 保留 |det| < 1e-15 的绝对阈值，nullopt 只表达该判据拒绝，不代表非法数值检测。构造、访问、基础算术及工厂补齐 constexpr/noexcept；C++20 下 norm 的 sqrt 与 inverse 的浮点 abs 未保证常量求值，这两口仅补 noexcept。Mat3::Zeros 简化为 return {}。

本轮验证：MSVC Release /W4 /WX 增量构建、公开头编译及 CTest 2/2 通过；新增常量求值与 noexcept 编译期断言，保留原有求逆和阈值验证。

2026-11-12 用户定：Vec3 删除 valid_、Empty()、bool 转换和全部有效性判断，只保存三个 double。缺测由使用方的 std::optional<Vec3> 表达：风廓线每层及 windAt 返回值均使用 optional，插值遇到缺测返回 nullopt，有效静风仍为零向量。补齐 Vec3 的二元减法和一元取负，以及 Mat3 * double；不增加角色状态、视图或自由运算符。此决定取代此前保留 Vec3 有效位的约定。

本轮验证：MSVC Release /W4 /WX、公开头编译及 CTest 2/2 通过；覆盖纯三分量约束、向量减法/取负、矩阵数乘、缺测插值与静风、反演缺测及径向缺测传播。

2026-11-12 用户定：Mat3 删除 `valid_`、bool 转换、`Empty()` 及相关判断，只保存九个数。`inverse()` 返回 `std::optional<Mat3>`，沿用 `|det| < 1e-15` 的判据，失败返回 `std::nullopt`；风廓线反演和最近旋转迭代先判空再使用结果。SO3 求逆仍直接转置，Vec3 缺测有效位本轮保持。此决定取代下方前一轮保留矩阵有效性的约定。

本轮验证：MSVC Release /W4 /WX 与公开头独立编译通过，Algorithm CTest 2/2 通过（正常求逆、零矩阵、非零奇异矩阵及原阈值拒绝）；本地 Algorithm 下游设备/任务测试程序增量构建和 `device_lifecycle` 1/1 通过。主程序固定依赖未改，未推送。

2026-11-12 用户定：Mat3 私有继承 `std::array<double, 9>`，删除二维数组成员，`operator()(r,c)` 按行优先索引访问。默认/零矩阵、单位/无效矩阵及运算的有效性传播保持。Vec3 删除自由函数 `double * Vec3`，所有调用统一为类内成员 `Vec3 * double`；不使用 friend，不新增视图接口。

Mat3 本轮验证：MSVC Release /W4 /WX、公开头独立编译、Algorithm CTest 2/2 通过；覆盖非对称矩阵乘法、转置、求逆、行列式、读写索引、默认/单位/零矩阵和无效传播。使用本地 Algorithm 的下游设备/任务测试程序增量构建及 `device_lifecycle` 1/1 通过；主程序固定依赖未改，未推送。

2026-11-12 用户定：`Vec3` 私有继承 `std::array<double, 3>`，删除重复数组成员 `v_`；默认构造、Zeros 和 Empty 仍将三个分量归零。x/y/z、有效性及现有向量运算保持，数组下标和容器接口不对外公开，不新增视图接口；Mat3 不变。

Vec3 本轮验证：Windows / MSVC Release /W4 /WX 与公开头独立编译通过，Algorithm CTest 2/2（包含私有继承编译期约束、零初始化、有效性传播、复制赋值及向量运算）；下游设备/任务测试程序增量构建通过，`device_lifecycle` 1/1 通过。仅本地源码验证，未更新主程序固定依赖，未推送。

2026-11-12 用户定：`GaussFit(const std::span<const double>&, int maxIter = 50, double tol = 1e-6)` 及内部算法步骤统一借用只读连续视图，长度由视图提供，不再接受裸指针加长度。支持 vector、array 和谱行子视图，构造期同步完成拟合，只保存结果；调用方须保证输入在调用期间有效。`RadialWind::Calc` 直接传 `spectrum.row(row)`，不复制谱行，不要求长度在编译期确定。GaussFit 头文件只依赖标准库，拟合公式、迭代与初值规则保持。

本轮验证：Windows / MSVC / Qt 6.11.2，`build-1110` Release /W4 /WX、公开头独立编译与 CTest 2/2 通过；独立 GaussFit 测试不链接 Qt/OpenMP，覆盖 array、vector、子视图、临时容器、空输入及短谱。主程序 `build/virtual-lifecycle` 使用本地 Algorithm 源码，增量构建及仿真/采集/取消链测试 8/8 通过。未更新主程序远端固定依赖，未推送。

2026-11-10 用户定（二维线性数组）：新增 `LinearArray2D<T>`（继承 std::vector<T> 的行主序长扁平数组，带 rows/columns 与行、列两条轴的起点和步长；`rowPosition`、`columnPosition`、`row`、`sameAxes`、`axes`、`complete`、`hasValidAxes`）。`RadialWind::Calc(spectrum, metersPerSecondPerMHz, zeroWindMHz)` 直接收二维功率谱（列轴为频率 MHz），返回轴取行轴（斜距）的 `LinearArray` 风速与 CNR；带内判据为 `RadialWind::inBand`。

2026-11-10 用户定（波长与抽稀）：新增 `RadialWind::metersPerSecondPerMHz(λ) = λ/2 × 10⁶`（相干多普勒 v = λ·f_D/2，1550 nm → 0.775 m/s/MHz）。

几何换算、径向风与风廓线反演、风场和谱合成的数学工具。Windows / Linux，C++20，CMake ≥ 3.28。

## 边界与依赖

- Qt ≥ 6.8.3；Qt 由使用环境提供，不在仓库中打包。
- 上游：无其他项目模块。已有同名 CMake 目标时复用；否则 FetchContent 拉取固定完整提交。
- 本仓库不依赖 LiDAR_DataACQ 源码、应用目录或设备型号；不包含第三方二进制。
- 只依赖 Qt Core 容器/数值工具和 OpenMP；不依赖设备、QML 或图表。时间使用标准 system_clock::time_point。

## 独立构建和验证

安装对应 Qt 开发包，然后执行（将路径替换为本机 Qt 前缀）：

```sh
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/Qt/6.8.3/platform -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 2
ctest --test-dir build -C Release --output-on-failure
```

Windows 在安装 MSVC 的环境运行以上命令，Qt 选择对应 MSVC 构建；Linux 使用 GCC 与 OpenMP 开发环境。
测试逐个独立编译公开头、拒绝意外加载 GUI/QML，并运行契约检查。GitHub Actions 在 Windows/Linux 使用 Qt 6.11.2 验证；最低版本声明与最新验证版本是不同概念。

## 接入应用

```cmake
include(FetchContent)
FetchContent_Declare(lidar_algorithm
    GIT_REPOSITORY https://github.com/Lateef-ZHOU/Algorithm.git
    GIT_TAG <经过验证的完整提交号>)
FetchContent_MakeAvailable(lidar_algorithm)
target_link_libraries(my_app PRIVATE Lidar::Algorithm)
```

从仓库提交列表选择固定版本；示例占位值必须替换，不使用浮动分支保证可复现。多个模块共用已有上游目标，应用若需覆盖上游版本应先统一声明并创建它们。标准 `FETCHCONTENT_SOURCE_DIR_LIDAR_模块名`（模块名大写无分隔）可用于本地开发，发布验证应取消覆盖并实际拉取远端。

## 线性数组与风廓线帧

`LinearArray<T>`（`LinearArray.h`）继承 `std::vector<T>`，另带 `start`、`step`：第 i 个元素位于 `positionAt(i) = start + i·step`；`hasValidAxis()` 要求两者有限且步长为正，`sameAxis()` 比较起点、步长与个数。凡是传达"等间隔位置 + 逐点数值"的签名都用它表达。

- `VerticalWindProfileUnit{at, LinearArray<Vec3> winds}`：第 i 层高度 = `winds.positionAt(i)`；`VerticalWindProfileHistory` 为定长整帧环。
- `WindProfile::Input{dir, LinearArray<double> ws}`：`ws` 的轴是斜距。`Calc(beams, at)` 要求各束同一斜距网格，高度起点与层距 = 斜距起点与门距 × sin(平均仰角)。
- `RadialWind::Result` 为逐门 `std::vector<double>`，距离轴由调用方的通道规格给出。
- 斜距约定：起点由各卡通道规格显式给出（现有各卡第 0 门在 0 m）；`LidarForward::Detector` 只有门起点与门距两个数，就地按 起点 + k·门距 计算。`RangeGate.h` 已删除。

2026-11-10 验证：Windows / MSVC / Qt 6.11.2，build-1110 Release /W4 /WX 零诊断、公开头独立编译、CTest 1/1。

## 来源与许可

从 [LiDAR_DataACQ](https://github.com/Lateef-ZHOU/LiDAR_DataACQ) 的模块分离提交 `94ad6f8` 提取；初始分仓保持运行逻辑，独立整理构建、验证与发布入口。

自有代码采用 [MIT](LICENSE)，Copyright (c) 2026 周涛 (ZHOU TAO)。第三方依赖不随本仓库改为 MIT，参见 [依赖说明](THIRD_PARTY_NOTICES.md)。

## 源码目录（2026-11-03）

公开文件直接放在 `include/`，引用时使用文件名，不再携带原单仓库的业务目录前缀。CMake 目标名称、C++ 类型和 QML 模块名保持不变；使用方须同步更新头文件路径及固定依赖版本。

目录整理验证（2026-11-03）：Windows Qt 6.11.2 / MSVC：公开头独立编译、CTest 1/1 通过。本轮通过本地源码覆盖验证，固定依赖同步更新到本地提交；尚未推送，不代表已验证远端拉取。
