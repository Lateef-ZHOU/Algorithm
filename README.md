## 头文件目录

- `include/Math/` 提供矩阵、向量、旋转和线性方程求解。
- `include/Fit/` 提供通用最小二乘与高斯拟合。
- `include/Grid/` 提供坐标映射、一维数组、二维网格和平滑。
- `include/History/` 提供墙钟历史。共享的 `ObjectPolicy.h` 放在 `include/` 根目录。

链接 `Lidar::Algorithm` 的调用方可以沿用原来的短头文件名。直接使用编译器时，可把 `include/` 加入搜索路径并使用带目录的头文件名，例如 `<Fit/GaussianFit.h>`。

`Math/Matrix.h` 提供 `LinAlg::Matrix<Row, Col>`，以单个 `std::array<double, Row * Col>` 按行主序存储。编译期要求行列数均为正。矩阵默认初始化为零，可按行构造。左值矩阵的 `[row]` 借出该行的定长 `span`，通过 `[row][col]` 访问元素。同尺寸矩阵可逐元素加减，`matrix * scalar` 可数乘，结果均为 `Matrix<Row, Col>`。`matrix / scalar` 返回 `std::optional<Matrix<Row, Col>>`，除数绝对值小于 `1e-12` 时返回 `std::nullopt`。`Matrix<Row, Col>` 可乘 `Matrix<Col, RightCol>`，返回 `Matrix<Row, RightCol>`。`transpose()` 返回 `Matrix<Col, Row>`，原 `[row][col]` 的值位于结果的 `[col][row]`。

`LinAlg::solveByPivotedGaussianElimination()` 定义在 `Math/Matrix.h` 中，按值接收系数矩阵 `Matrix<N, N>` 和右端列向量 `ColumnVector<N>`，返回 `std::optional<ColumnVector<N>>`。高斯消元时在当前列按绝对值选取主元，主元非有限或绝对值小于 `1e-15`、回代结果非有限时返回 `std::nullopt`。

`LinAlg::SquareMatrix<N>` 继承 `Matrix<N, N>`，提供单位矩阵、行列式、代数余子式和求逆。`scaleDiagonal(factor)` 将主对角元素原地乘以 `factor`。三阶及以下按余子式展开行列式，高阶用选主元消元。`cofactor(row, col)` 按零基下标删去指定行和列，再将子矩阵的行列式乘以 `(-1)^(row + col)`，`1×1` 方阵的代数余子式为 `1`。`inverse()` 用伴随矩阵求逆，行列式绝对值小于 `1e-15` 时返回空。

`LinAlg::RowVector<N>` 和 `LinAlg::ColumnVector<N>` 分别是 `Matrix<1, N>` 和 `Matrix<N, 1>` 的别名。列向量的点积与范数由 `LinAlg::dot()`、`LinAlg::norm2()` 和 `LinAlg::norm()` 计算。`SO3` 公开继承 `SquareMatrix<3>`，直接访问分量使用只读的 `operator()(row, col)`。

## 通用最小二乘拟合

`LeastSquaresFit<N, SampleCount>` 提供 Levenberg–Marquardt 迭代。`N` 为参数个数，`SampleCount` 为编译期确定的观测点数，须大于 0。空谱由调用方处理。每个 `ParameterRange` 按下界、初值和上界构造，持有固定上下界和一个可更新的值。构造时校验区间并钳住初值，可用无穷表示无界。非法上下界抛出 `std::invalid_argument`，钳位后仍非有限的初值抛出 `std::domain_error`。每轮复制当前 `ParameterRanges`，把 LM 求出的各项增量传给 `applyDelta(delta)`，由它将增量加到当前值并按上下界钳位。整组更新成功后计算候选误差，任一项失败则丢弃候选并加大阻尼。整组误差下降后，`setValue(candidate)` 直接接纳已校验的值，调用方须保证候选与当前参数的上下界相同。接受后，若平方误差的相对下降量 `(sse - nextSse) / sse` 小于 `tol`，则停止迭代。拟合返回该 `const ParameterRanges`，目标序列以定长 `std::span` 在同步拟合期间借用，`x` 为零基采样下标。

`fit()`、模型预测和误差比较共用类模板给出的 `SampleCount`。每个模型实现纯虚函数 `predict()`，按值返回 `ColumnVector<SampleCount>`，第 `i` 行对应 `x = i`。样本不足 `N` 点时直接返回初值。进入迭代前，`fit()` 将观测值排成列向量，误差由 `LinAlg::norm2(observed - predicted)` 计算。纯虚函数 `evaluate()` 返回 `Matrix<SampleCount, N>` 雅可比矩阵和 `ColumnVector<SampleCount>` 预测列向量，行与采样下标对应。`normalEquations()` 用 `J.transpose() * J` 和 `J.transpose() * residuals` 组装系数方阵和右端项，再调用 `scaleDiagonal(1.0 + lambda)` 加入阻尼。拟合器把方阵和右端列向量交给 `LinAlg::solveByPivotedGaussianElimination()`，得到参数增量列向量。

`GaussianFit.h` 的 `GaussFit<SampleCount>` 给出带常数本底的单峰高斯模型。点数可由调用方显式指定，也可从传入的定长 `span` 推导。高斯在循环外读取参数，并返回预测列向量。预测和组合求值共用指数表达式。`GaussFit(y, maxIter, tol)` 用谱两端估计本底，用最高频点和半高宽给出初值。`GaussFit(y, initial, maxIter, tol)` 直接从传入的 `GaussianParams` 起步。峰宽下界为 `1e-6` bin，初值无法钳为有限值时交回该组初值。各谱宽共用 `GaussianParams` 类型，通过只读成员 `params` 提供结果。

## 静态轴映射与二维网格

`AxisMapping.h` 提供线性轴、单调表和任意表映射。`Grid2D.h` 提供固定存储 `double` 的行主序定长网格，行列尺寸由两个映射确定，行列乘积须在 `std::size_t` 范围内。`Grid2D` 的构造和析构均为 `protected`，由具体网格类型公开构造并持有。网格以 `static constexpr` 共享行轴对象 `rowAxis`，列轴参数通过 `ColumnAxisType` 读取。网格只从左值借出只读行视图，借用不延长网格寿命，网格保持固定身份。

`MappingLike` 要求静态点数类型为 `std::size_t`，公开继承对应点数的 `Mapping<Count>`，并可默认构造。直接派生的轴也可满足该约束。`Mapping` 的模板约束要求 `Count > 0`。静态成员 `count` 是坐标项数，合法下标为 `[0, count)`。模板参数 `Count`、成员 `count` 和 `at()` 的下标均为 `std::size_t`。插值先检查下标的有限性，在首末点及外侧直接返回 `at(0)` 或 `at(count - 1)`，区间内用 `std::lerp` 插值。`LinearMappingLike` 通过继承关系识别线性轴，也接受它的派生类型。

`MonotonicMapping` 是独立的非模板反查接口，通过纯虚 `indexAt()` 返回分数下标。`Mapping<Count>` 提供点数、正向查值和插值。`MonotonicMappingLike` 要求轴满足 `MappingLike` 并公开、无歧义地继承 `MonotonicMapping`。

`LinearMapping` 直接传点数给基类，用起点和步长表达线性轴。零步长直接返回下标 0。非零步长的反查以可排序的坐标为输入，按步长换算后用 `std::clamp` 将下标限制在 `[0, count]`。

`TableGeneratorLike` 要求具体生成器声明正的静态坐标项数 `size`，类型为 `std::size_t`，并提供返回 `std::array<double, size>` 的静态 `makeCoordinates()`。`TableMapping<Generator>` 在编译期生成并保存坐标表，直接以 `size` 作为点数。`TableMapping` 可直接用于任意顺序的坐标，提供 `at()` 和按下标插值。`MonotonicTableMapping` 共用基类的 `edges` 和 `at()`，在编译期校验坐标有限且单调，并通过独立的 `MonotonicMapping` 接口实现反查。反查的非有限输入返回 NaN，平轴的有限输入返回 0。其余表按轴向处理越界，命中重复坐标时返回首次出现的下标。

`Array1D<Axis>` 的元素固定为 `double`，长度由静态轴决定。`shareValues()` 返回底层定长数组的只读共享指针，与原帧共用控制块。

## 单轴网格平滑

`GridSmoothing.h` 的 `smoothAlong<Axis>(source, weights)` 接收只读共享网格和窗向量，返回具有相同具体类型的 `std::shared_ptr<const Grid>`。`smoothAverage<Axis, Window>()`、`smoothHann<Axis, Window>()` 和 `smoothGaussian<Axis, Window>()` 分别生成窗口，然后共用 `smoothAlong()`。`GridAxis::Row` 固定列下标，沿行下标平滑。`GridAxis::Column` 固定行下标，沿列下标平滑。对功率谱，这两轴分别是距离和频率。每次调用用 OpenMP 按整行静态分配，线程数由运行时决定。行向每个窗系数定位一次源行，再沿整行连续乘加。列向完整窗口直接连续读取，边缘窗口才钳位下标。

自定义权重用 `LinAlg::RowVector<Window>` 表示，按所选轴的下标顺序排列，第 `Window / 2` 项对应当前格点。均值默认 3 点，各点等权。Hann 用对称窗，默认 7 点。高斯默认 3 点，标准差取 `Window / 5.0` 个格点。权重由矩阵标量除法按和值归一化。输入为空指针或归一化失败时返回空指针。网格外使用最近端点，窗口长于所选轴时也适用。 [Hann 窗公式](https://www.mathworks.com/help/signal/ref/hann.html) · [高斯窗宽度](https://www.mathworks.com/matlabcentral/answers/406563-how-does-smoothdata-function-using-gaussian-method-define-the-standard-deviation-for-different-w#answer_326190)

```cpp
const auto averaged = smoothAverage<GridAxis::Row>(source);
const auto hann = smoothHann<GridAxis::Column>(averaged);
const auto gaussian = smoothGaussian<GridAxis::Column>(averaged);
```

包含 `GridSmoothing.h` 的 CMake 目标需查找 OpenMP 的 CXX 组件，并在 `Lidar::Algorithm` 之外链接 `OpenMP::OpenMP_CXX`。

## 2026-11-26：墙钟元素（用户定）

`WallClockHistory<T>` 只接受 `WallClockElement<Data>` 的具体实例类型或其公开派生类，且入环元素必须能公开、无歧义地转换为系统墙钟时间点。追加、排序和区间抽取统一按该时间点取时。大帧以只读共享指针作为载荷，时间在入环时确定。

`WallClockElement<Data>` 公开继承载荷和系统墙钟时间点，因此载荷必须是非 `final` 的值类型。仅传时间时，载荷必须可默认构造。显式传入时间和载荷时，载荷可以只提供带参构造。

构造时容量下限为 1。传入 0 会创建一个初始为空的单槽历史，每次接收更晚的记录便覆盖上一条。

按 `ObjectPolicy.h` 分类，`WallClockElement<Data>` 属于 `ValueObject`。载荷以及实际入环的派生元素均须支持复制、移动构造和赋值，覆盖旧记录时连同时间一起替换。历史容器 `WallClockHistory<T>` 属于 `StationaryObject`，所有权通过指针转交。

2026-11-26 已复审 `49408fc..d5c7ec5` 并回冻，后续修改须用户显式确认。已核对对象分类、入环约束和借用生命周期，覆盖角度图、风羽图及仿真场景。Windows Release 公开头独立编译通过，Algorithm、ChartCore 和主程序分别通过 4/4、4/4 和 8/8 项测试，QML 检查通过，8 秒离屏启动日志与上一轮一致。

## 2026-11-20：删除 LinearArray.h 并冻结（用户定）

`LinearArray.h` 整体删除。一维 `LinearArray<T>` 与 `LinearSeriesPtr` 已无生产用户；二维 `LinearArray2D<T>` 在 ChartCore 中仅作功率谱轴配置，已迁入 `SurfaceGrid`（持有行列数与两条轴的起点/步长，提供 `hasValidAxes`/`sameAxes`/`rowPosition`/`columnPosition`），不再继承 `std::vector`。Algorithm 保留 Matrix、SO3、GaussFit、WallClockHistory、ObjectPolicy；本库已冻结，修改须用户显式确认。

验证：Algorithm build-core Release 零警告、CTest 4/4；ChartCore build-current Release 零警告、CTest 4/4；FamilyCore CTest 16/16；cdl5Device CTest 3/3；主程序 Release 零警告、CTest 8/8、8 秒冒烟与基线一致。

## 2026-11-14：二维谱行仅从左值借用（用户定）

`LinearArray2D::row()` 限定为 `const &`，`const &&` 重载显式删除；普通和 const 左值均可调用，右值均拒绝。返回的 span 不保活原数组，使用期间须保证原数组存活、底层存储未失效且行布局不变；完整网格与有效行下标仍由调用方保证。算法、行主序布局、共享份额传输与 UICore 依赖保持不变。

Windows/MSVC Release 增量构建与公开头独立编译通过；object_policy 和 module_smoke 2/2 通过，包含四种值类别的编译期断言。本轮未推送。

## 2026-11-14：族算法归入 FamilyCore（用户定）

本库现仅保留 Matrix、SO3、GaussFit、LinearArray、WallClockHistory 和 ObjectPolicy。DAQChannelSpec、RadialWind、WindProfile 移入 FamilyCore 的 DAQFamily；GimbalModel、SiteCalibration 移入 GMBFamily；LidarForward 移入 SimCardDevice。删除旧头，不提供转发入口。

CMake 不再查找或链接 Qt/OpenMP。族测试随实现迁移，Qt 元类型检查放在 FamilyCore 的 Qt 边界测试。通用数学、历史抽取、四束历史与数值算法不变。Windows/MSVC 独立新目录 build-core 的公开头构建与 CTest 4/4 通过。GitHub 工作流同步去掉 Qt 安装；本轮未执行线上或 Linux 检查，不推送。

## 2026-11-14：删除 WindField.h（用户定）

Windows/MSVC Release 与公开头编译通过，CTest 6/6。

仿真真值统一为 `VerticalWindProfileUnit<SimCardChannelSpec>`，使用 450 层、0 m 起点、60 m 间距及 90° 高度角，保持原真值高度网格。帧在最终地址填充后发布只读共享份额，场景历史、在途采样与真值图共用原数组；不新增包装层。`WindField.h` 与其动态 `Frame`、工厂入口删除。

匀强、线性剪切的生成收回 SimCardDevice 的 `WindFieldSource::field<Spec>`；算法层 `WindProfile::windAt` 直接采样新帧，保留 ENU 插值、边界外取端值、精确节点和缺测行为。投影后网格仍检查有限正步长；层数和规格轴由编译期约束。时域变化、随机序列、固定累积窗口、四束反演、保存格式与取消链不变。下方历史记录中 WindField/视图相关旧接口由本条取代。本轮不推送。

## 2026-11-14 风廓线头文件整理（用户定）

WindProfile.h 删除无用的 <cstddef>；四束历史、算法和原帧数据布局不变。

Windows/MSVC Release 增量构建及公开头独立编译通过，CTest 6/6；主程序增量构建和 8 秒离屏冒烟通过。本轮不推送。

## 2026-11-14 四束约束注释整理（用户定）

WindProfile::kBeams 的四束是当前业务接收下限、历史容量与计划编排约定，并非三个风分量的数学最小束数。修改束数须同步计划与页面；本轮仅纠正注释，算法及四束历史不变。

Windows/MSVC Release 增量构建、公开头独立编译及 CTest 6/6 通过。 本轮不推送。

## 2026-11-14 风廓线原帧直接传输（用户定）

删除 WindProfileView、VerticalWindProfilePtr 和 shareWindProfile。WindProfile::Calc<Spec> 的只读 VerticalWindProfileUnit<Spec> 原帧直接交给 DAQ、绘图和保存；不另建数据包装或复制风矢量。仿真仍使用 WindField::Frame。四束输入、反演算法、缺测与静风语义保持。Windows/MSVC Release 构建和公开头编译通过，CTest 6/6。 本轮不推送。

## 2026-11-13 风廓线接口整理（用户定）

删除仅测试使用的 heightAt，保留高度起点和步进接口，测试直接验证二者。VerticalWindProfileUnit 构造函数按 Spec 的默认构造补条件 noexcept，与 Spectrum、RadialWind 一致；清理无用的 <utility>。数据布局、四束历史和算法不变。

## 2026-11-13 通道规格与借用入口（用户定）

DAQChannelSpec 要求规格可默认构造且非 final，与三类帧继承规格的实际需求一致。Spectrum::row 仅接受左值，拒绝可写或只读右值；返回的 span 不保活原谱，原谱销毁前须结束借用。越界仍返回空视图，数据布局、四束历史和算法不变。

## 2026-11-13 数组传输收尾（用户定）

角度窗口以 WorldPoseHistoryPtr（shared_ptr<const WorldPoseHistory>）跨界面与采样边界传输：只构建一次快照，不从 QVariant 再复制姿态列表。无有效窗口用空份额表示；QML 登记仍在 ChartCore。

WindField 工厂直接接收墙钟、网格起点、步进和数量，仅创建最终风场，不再要求调用者分配空白模板帧。WindProfile::Calc 内直接实现反演，删除 detail::solve 薄转发。DAQChannelSpec.h 的数据定义按 Spectrum、RadialWind、VerticalWindProfileUnit 排列；规格约束、算法与四束历史不变。

# Algorithm

## 墙钟环形历史（2026-11-13 用户定）

`DAQChannelSpec.h` 定义 `VerticalWindProfileUnit<Spec>`，直接公开继承具体 Spec 和 `std::array<std::optional<LinAlg::Vec3>, Spec::rangeGateCount>`，构造时固定 const 时间戳与平均高度角，不再设置通用墙钟数组中间层。高度由规格斜距乘以高度角的正弦得到。元素可在构建期间逐项写入，整帧禁止复制与移动；公开数组接口的借用遵循标准容器生命周期，`values()` 只接受左值。`ImmutableWallClockFrame` 约束 const 时间，原 `WallClockElement` 不变。

`WindProfile::Calc<Spec>` 校验输入网格匹配静态规格，直接创建最终帧并逐门填入，完成后交出 `shared_ptr<const VerticalWindProfileUnit<Spec>>`，不搬运局部整帧数组。发布后不得保留可写别名继续修改。缺测仍为 nullopt，静风仍为有效零向量。历史环覆盖共享指针，不覆盖不可变帧对象；取出的共享指针可独立保活，单纯借用的 span/迭代器不保活。

绘图、QML 和异构通道保存边界通过 `shareWindProfile` 取得 `VerticalWindProfilePtr`（只读 `WindProfileView`）。视图持有原帧份额及时间/高度轴、只读 span，风矢量数组不复制；这是一次边界视图分配，非每层分配。直接构造视图要求非空份额，工厂对空份额返回空。虚拟风场不是采集通道，独立使用 `WindField::Frame` 的动态高度网格和 const 时间，禁止复制、保留转移缓冲区的移动构造，再以只读份额进入同一消费边界。算法数据类型不引入 Qt。

`WallClockHistory<T, TimeOf>` 显式禁止复制，保留转移环形缓冲的移动操作。使用 Boost.CircularBuffer 1.88：构造指定正容量，首条直接接收；此后仅接收严格晚于末条的元素，重复/倒退时间返回 false 且不改环。成功追加返回 true，未满填充，满后覆盖最旧元素。`WallClockElement` 在编译期要求时间提取结果为 `std::chrono::system_clock::time_point`；支持值、只读帧份额及复合场景，不另存时间副本。

`extract(from, to)` 先处理空历史，再以 `[max(from, 首条时间), min(to, 末条时间)]` 求闭区间交集。交集起点大于终点时返回空，相等仍是有效窗口；无交集及反向窗口统一由这一判断处理。然后借出最后一条不晚于交集起点的记录及其后不晚于交集终点的记录。交集起点保证不早于首条，不再需要对二分结果补首条分支。部分覆盖也可返回，窗口落在相邻采样之间仍保留前值；业务所需的完整起点覆盖由消费者判断，虚拟合成器保留该校验。返回范围不保活，不得跨历史修改/销毁使用；后台消费者自行复制所需值或只读份额。历史元素及其时间须保持有效、只读，线程同步归持有方。顺序在 append 中以 O(1) 检查，extract 直接以 O(log N) 二分定位，不再全环扫描。墙钟回拨时保留已有历史，直到时间超过末条才恢复接收，不排序或清空。首末边界相等算相交，终点保持闭区间。

借用接口 `at/back/begin/end/extract` 只接受左值，普通及 const 右值重载均显式删除，避免直接从临时历史借出悬空对象。复制范围不复制元素，也不延长历史寿命；追加、赋值、移动或销毁涉及的历史前，必须结束已有引用、迭代器和范围的使用。异步留存需复制值或拥有型份额。移后源对象仅用于销毁或重新赋值，不保证保留正容量；重新赋值后方可追加。删除无调用方的 `capacity()` 公开入口，不新增状态；时间顺序的新准入规则以上段为准。

借用边界整理验证：MSVC Release /W4 /WX 增量构建和公开头独立编译通过，Algorithm CTest 4/4；使用本地 Algorithm 的 ChartCore 增量构建及角度历史、风羽、模块冒烟 3/3 通过。新增普通/const 左值允许、右值拒绝及 capacity 不公开的编译期断言；运行验证覆盖移动构造与移动赋值后的抽取、移出对象重新赋值后复用、拥有型元素快照在原历史销毁后保活。本轮未做 Linux 实测，未推送。

转台角度与仿真风场复用此抽取规则。风羽图复用整帧环；DAQ 四束编排环仍按任务顺序工作，不改为时间窗口。Qt 元类型登记仍留在界面边界。

窗口交集整理验证：MSVC Release /W4 /WX 增量构建与公开头编译通过，Algorithm 4/4、配套 ChartCore 角度历史/风羽/模块冒烟 3/3。新增单元素、首末相等、部分覆盖、全覆盖、两侧无交集、采样间隙前值及跨环边界验证；虚拟合成器的完整起点覆盖校验未改。本轮未做 Linux 实测，未推送。

交集表达式简化验证：改为先用 max/min 求交集再二分抽取，行为不变；MSVC Release /W4 /WX 增量构建、公开头独立编译和 Algorithm CTest 4/4 通过，沿用上述边界与生命周期回归。本次未重跑下游及 Linux，未推送。

验证：Windows/MSVC Release /W4 /WX 构建、公开头独立编译及 CTest 4/4 通过。新增无 Qt/OpenMP 链接的历史专项，覆盖填充/覆盖、环绕、前值覆盖、重复和倒退时间的入环拒绝及恢复、只读快照的寿命。公式与既有风场回归通过；本轮未做 Linux 实测，未推送。


## 静态功率谱与径向风（2026-11-13 用户定）

删除 `SpectrumLike` 概念及原头文件。`DAQChannelSpec` 独立放在 `DAQChannelSpec.h`，约束不带数据的静态规格：名称、距离门数量 `rangeGateCount`、每门频点数量 `frequencyBinCount`、两条轴、波长和零风速参考。尺寸和其他参数必须为 const，并保持原有编译期求值约束；规格里的 static constexpr 已隐含 const。constexpr 不是可由 concept 匹配的类型限定符；现有约束检查只读性及常量表达式可用性，不能也不需要辨认声明是否写了 constexpr 关键字。测试逐项拒绝九个字段的运行期初始化 const 版本。

两条轴的约束也在概念中完成：起点必须有限，步长必须有限且大于零，非法静态规格不能实例化。C++20 使用 double 有限上下界比较，不依赖 std::isfinite 的编译期支持；Spectrum 不再提供 hasValidAxes。动态二维传输对象仍在计算入口校验轴与数据完整性，拟合公式不变。

`Spectrum<Spec>` 紧随 `DAQChannelSpec.h` 中的概念定义，不再单设 Spectrum.h。它是带数据的模板类，公开继承符合 `DAQChannelSpec` 的规格，私有继承固定长度 `std::array<double, rangeGateCount * frequencyBinCount>`，删除 values 成员。只开放数组下标读写和只读谱行；不公开底层数组转换。删除 rows/columns、rowStart/rowStep、columnStart/columnStep 的重复名称，静态谱直接读取规格的距离/频率字段。距离门逐行、频点逐列，构造即零初始化；不提供 complete，采集完成由 Collector 判断。row 下标超出距离门数量时返回空 span，在计算指针前检查范围，保留 constexpr/noexcept。大型谱应在堆上原地构造，避免大数组临时对象占用线程栈。

`RadialWindCalculation::Calc` 的静态入口只接受 `Spectrum<Spec>`，默认使用规格的波长和零风速参考，允许显式传入辅助换算参数。现有 DAQChannel 尚未迁移其二维传输对象，故保留明确接收 `LinearArray2D<double>` 的重载，两种入口共用算法实现。删除任意同形容器/视图的公开读取契约，不另建替代概念；具体视图方案之后另定。拟合、风速/CNR 公式、无效输入处理及 OpenMP 并行不变。

新增 `RadialWind<Spec>`，与 Spectrum 同在 DAQChannelSpec.h：公开继承规格、私有继承 std::array<double, Spec::rangeGateCount>，每门一个风速值（m/s），零初始化，仅公开下标读写；无额外轴副本、完成位或动态分配。旧计算命名空间改为 RadialWindCalculation，避免与数据类型重名。本轮建立类型，现有 Calc 结果、CNR、风廓线与传输边界仍保留 LinearArray，算法不变。验证覆盖静态尺寸、私有数组继承、无额外存储、零初始化、下标读写、独立复制和非法规格拒绝。MSVC Release 增量构建及公开头编译通过；Algorithm 3/3、TaskCore 5/5、LidarQDevice 1/1、SimCardDevice 2/2 通过。

后续待办：采集卡实际搭配的激光器不能由型号长期写死，波长及必要标定参数之后改由官邸持有、计算时交入。动态参数的持有位置、修改时机和保存元数据届时统一；本轮不新增设置或缓存。径向风计算产物接入与风廓线类型另行整理。

验证：MSVC Release /W4 /WX 与公开头独立编译通过，Algorithm 3/3。保留静态规格、数组布局、默认/显式换算、输入不改写及无效谱检查，保留公开入口拒绝任意同形对象、裸 array/span 和 float 谱的断言；补齐数组私有继承、无额外实例存储、const/可写下标和重复接口已移除的断言。补齐首末有效谱行、首个越界下标及 size_t 最大值返回空视图的编译期验证。仅本地提交，未推送。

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

2026-11-12 用户定：`GaussFit(const std::span<const double>&, int maxIter = 50, double tol = 1e-6)` 及内部算法步骤统一借用只读连续视图，长度由视图提供，不再接受裸指针加长度。支持 vector、array 和谱行子视图，构造期同步完成拟合，只保存结果；调用方须保证输入在调用期间有效。`RadialWindCalculation::Calc` 直接传 `spectrum.row(row)`，不复制谱行，不要求长度在编译期确定。GaussFit 头文件只依赖标准库，拟合公式、迭代与初值规则保持。

本轮验证：Windows / MSVC / Qt 6.11.2，`build-1110` Release /W4 /WX、公开头独立编译与 CTest 2/2 通过；独立 GaussFit 测试不链接 Qt/OpenMP，覆盖 array、vector、子视图、临时容器、空输入及短谱。主程序 `build/virtual-lifecycle` 使用本地 Algorithm 源码，增量构建及仿真/采集/取消链测试 8/8 通过。未更新主程序远端固定依赖，未推送。

2026-11-10 用户定（二维线性数组）：新增 `LinearArray2D<T>`（继承 std::vector<T> 的行主序长扁平数组，带 rows/columns 与行、列两条轴的起点和步长；`rowPosition`、`columnPosition`、`row`、`sameAxes`、`axes`、`complete`、`hasValidAxes`）。`RadialWindCalculation::Calc(spectrum, metersPerSecondPerMHz, zeroWindMHz)` 直接收二维功率谱（列轴为频率 MHz），返回轴取行轴（斜距）的 `LinearArray` 风速与 CNR；带内判据为 `RadialWindCalculation::inBand`。

2026-11-10 用户定（波长与抽稀）：新增 `RadialWindCalculation::metersPerSecondPerMHz(λ) = λ/2 × 10⁶`（相干多普勒 v = λ·f_D/2，1550 nm → 0.775 m/s/MHz）。

通用矩阵与旋转、Gaussian 拟合、线性数组、对象操作约束及墙钟历史容器。Windows / Linux，C++20，CMake ≥ 3.28。族模型、族算法及仿真前向模型的现行归属见页首迁移说明；带日期的旧记录仅保留历史依据。

## 边界与依赖

- 上游：无其他项目模块。已有同名 CMake 目标时复用；否则 FetchContent 拉取固定完整提交。
- 本仓库不依赖 LiDAR_DataACQ 源码、应用目录或设备型号；不包含第三方二进制。
- 基础目标仅依赖标准库和 Boost.CircularBuffer ≥ 1.88。网格平滑由调用目标接入 OpenMP。时间使用标准 system_clock::time_point。Boost 优先复用宿主目标或安装包，否则按固定散列下载 1.88 归档。

## 独立构建和验证

安装 C++20 编译器与 CMake 后执行：

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 2
ctest --test-dir build -C Release --output-on-failure
```

Windows 使用 MSVC，Linux 使用支持 C++20 和 OpenMP 的编译器。测试检查基础目标的依赖隔离，公开头编译和平滑测试启用 OpenMP。GitHub Actions 的 Windows/Linux 工作流不再安装 Qt。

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

## 线性数组与历史容器

`LinearArray<T>`（`LinearArray.h`）继承 `std::vector<T>`，另带 `start`、`step`：第 i 个元素位于 `positionAt(i) = start + i·step`；`hasValidAxis()` 要求两者有限且步长为正，`sameAxis()` 比较起点、步长与个数。凡是传达"等间隔位置 + 逐点数值"的签名都用它表达。

- `WallClockHistory` 持有带墙钟的元素或共享份额；抽取结果是只读借用范围，不额外保活，修改或销毁历史前须结束借用。
- `VerticalWindProfileUnit`、风速与反演入口移入 FamilyCore；`LidarForward` 移入 SimCardDevice。它们的数组、轴和共享份额语义保持，不在本库保留转发头。

2026-11-10 验证：Windows / MSVC / Qt 6.11.2，build-1110 Release /W4 /WX 零诊断、公开头独立编译、CTest 1/1。

## 来源与许可

从 [LiDAR_DataACQ](https://github.com/Lateef-ZHOU/LiDAR_DataACQ) 的模块分离提交 `94ad6f8` 提取；初始分仓保持运行逻辑，独立整理构建、验证与发布入口。

自有代码采用 [MIT](LICENSE)，Copyright (c) 2026 周涛 (ZHOU TAO)。第三方依赖不随本仓库改为 MIT，参见 [依赖说明](THIRD_PARTY_NOTICES.md)。

## 源码目录（2026-11-03）

公开文件直接放在 `include/`，引用时使用文件名，不再携带原单仓库的业务目录前缀。CMake 目标名称、C++ 类型和 QML 模块名保持不变；使用方须同步更新头文件路径及固定依赖版本。

目录整理验证（2026-11-03）：Windows Qt 6.11.2 / MSVC：公开头独立编译、CTest 1/1 通过。本轮通过本地源码覆盖验证，固定依赖同步更新到本地提交；尚未推送，不代表已验证远端拉取。

本轮 Windows/MSVC Release 验证：5/5 通过，包含不可变整帧的编译期约束、数组不复制的共享视图与历史替换生命周期验证；独立头文件构建通过。暂未推送。

## 对象操作约束（2026-11-13 用户定）

`ObjectPolicy.h` 不依赖 Qt，提供 `DISABLE_COPY(Type)`、`DISABLE_MOVE(Type)`、`DISABLE_COPY_MOVE(Type)`。它们删除对应构造和赋值操作，不改变访问区，不生成构造、析构或额外状态。

- `ValueObject<T>`：检查类可析构、可复制构造/赋值、可移动构造/赋值；移动表达式允许退化为复制。小数学值、配置值和指针结果包使用这一类。
- `StationaryObject<T>` 要求禁止复制和移动。非 `final` 层的析构必须为 `protected`：外部不能直接调用，派生层能够接续析构。按具体类型持有和销毁的末端显式写 `final`。
- `RestrictedStationaryObject<T>` 在上述规则上额外要求外部不可析构，用于借用基类，也用于由指定删除器释放的 `final` 资源。
- `LifecycleLayer<T, Member, Bases...>` 要求至少列出一个必需基类；T 与每个基类相同或公开、无歧义地派生自它，并且 `Member` 恰为 `void (T::*)() noexcept`。在实际覆写处传入 `decltype(&T::PreDestruction)`。`FinalLifecycleLayer` 进一步要求 T 为 final 且非抽象；调用顺序由生命周期测试验证。
- concept 无法检查函数体或证明它写成 `= default`；默认特殊成员的源码要求仍靠审查。`ValueObject` 不强求无参构造：例如 `Joint` 必须给出转轴。构造/析构是否平凡、移动是否 `noexcept` 不是这两个 concept 的承诺。

`Vec3`、`Mat3`、`SO3`、`Joint`、具体姿态模型、拟合参数、标定输入/结果和前向模型配置已接入值类型断言。`GimbalModel` 是受保护的基类，通过具体模型检查其可用操作。只读构造的 `GaussFit` 与 `WindProfileView`（含层视图）归为固定对象。

`Spectrum<Spec>`、`RadialWind<Spec>`、`VerticalWindProfileUnit<Spec>`、`LinearArray<T>`、`LinearArray2D<T>`、`WindField::Frame` 和 `WallClockHistory` 全部禁止复制与移动。模板通过测试中的具体实例检查；算法循环仍按元素填充，数组和缺测语义不变。标准容器作为构建缓冲可以移动；不得通过显式基类转换绕过派生对象的禁令复制整帧。

旧传输数组同步迁移：`LinearSpectrumPtr` / `LinearSeriesPtr` 是只读共享份额，Qt/QML 登记仍归消费边界。DAQ 通道、风反演输入、绘图信号及保存路径传份额或同步借用，不再按值搬运大数组。`WindField` 工厂直接构建最终帧并返回只读份额。发布后不得保留可写别名并继续修改。

历史本体不再移动；需要改变容量时新建历史并替换所有者指针。借用不保活，追加/销毁前结束使用；移动所有者指针不移动对象，原借用仅在该对象继续存活期间有效。

验证记录见下文；本轮不推送。

2026-11-13 本轮验证：Windows/MSVC Release 构建及公开头独立编译通过；build-1110 中 CTest 6/6 通过。使用本地源码依赖，未验证 Linux 或远端拉取；暂不推送。

## 2026-11-14：删除无用户的轴副本入口（用户定）

删除 `LinearArray2D::axes()`；绘图边界继续直接构造轴配置，保留坐标计算、轴比较及谱行借用。数组布局、数值算法和只读共享份额传输不变。既有带日期的接口清单保留历史口径。本轮仅本地整理，不推送；验证记录见主程序维护操作。

