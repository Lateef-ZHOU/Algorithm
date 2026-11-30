#pragma once
#include <type_traits>

#define DISABLE_COPY(Type) \
    Type(const Type &) = delete; \
    Type &operator=(const Type &) = delete;
#define DISABLE_MOVE(Type) \
    Type(Type &&) = delete; \
    Type &operator=(Type &&) = delete;
#define DISABLE_COPY_MOVE(Type) DISABLE_COPY(Type) DISABLE_MOVE(Type)

// 检查操作能力，不反射函数体：无法证明特殊成员是否写成 = default。
// 值类型允许必要的带参构造，不要求默认构造出一个没有业务意义的值。
// 移动表达式可退化为复制；不承诺零成本转移或 noexcept。
template<class T>
concept ValueObject = std::is_class_v<T> && !std::is_const_v<T> && !std::is_volatile_v<T>
    && std::is_destructible_v<T> && std::is_copy_constructible_v<T> && std::is_copy_assignable_v<T>
    && std::is_move_constructible_v<T> && std::is_move_assignable_v<T>;

// 实例地址固定；所有权通过指针转交。禁移动也禁从右值退化为复制。
template<class T>
concept StationaryObject = std::is_class_v<T> && !std::is_const_v<T> && !std::is_volatile_v<T>
    && std::is_destructible_v<T> && !std::is_copy_constructible_v<T> && !std::is_copy_assignable_v<T>
    && !std::is_move_constructible_v<T> && !std::is_move_assignable_v<T>;

// 仅由派生类或指定删除器销毁的固定身份类型。new 表达式单独检查构造权限，
// 避免非公开析构令普通构造 traits 也返回 false；析构的具体访问区由类型声明决定。
template<class T>
concept RestrictedStationaryObject = std::is_class_v<T> && !std::is_const_v<T> && !std::is_volatile_v<T>
    && !std::is_destructible_v<T>
    && !requires(const T &source) { ::new T(source); }
    && !requires(T &&source) { ::new T(static_cast<T &&>(source)); }
    && !std::is_copy_assignable_v<T> && !std::is_move_assignable_v<T>;
