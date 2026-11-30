#pragma once
#include <concepts>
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

namespace object_policy_detail
{
template<class T>
struct DestructorProbe : T
{
    using Base = T;
    ~DestructorProbe(); // 只在 requires 中检查访问权限，无需构造或销毁探针。
    static constexpr bool canDestroyBase()
    {
        return requires(DestructorProbe *self) { self->Base::~Base(); };
    }
};
}

// 固定身份类型不可复制或移动；非 final 层的析构必须只对派生类开放。
// 用 new 单独检查构造，避免非公开析构掩盖了公开的复制或移动构造。
template<class T>
concept StationaryObject = std::is_class_v<T> && !std::is_const_v<T> && !std::is_volatile_v<T>
    && (std::is_final_v<T> || (!std::is_destructible_v<T> && object_policy_detail::DestructorProbe<T>::canDestroyBase()))
    && !requires(const T &source) { ::new T(source); }
    && !requires(T &&source) { ::new T(static_cast<T &&>(source)); }
    && !std::is_copy_assignable_v<T> && !std::is_move_assignable_v<T>;

// 需要单独锁定非公开析构的类型，包括由专用删除器释放的 final 资源。
template<class T>
concept RestrictedStationaryObject = StationaryObject<T> && !std::is_destructible_v<T>;

// 在覆写处传入 decltype(&T::PreDestruction)，并列出至少一个必需基类。
template<class T, class Member, class... Bases>
concept LifecycleLayer = (sizeof...(Bases) > 0) && (std::derived_from<T, Bases> && ...)
    && std::same_as<Member, void (T::*)() noexcept>;

template<class T, class Member, class... Bases>
concept FinalLifecycleLayer = LifecycleLayer<T, Member, Bases...> && std::is_final_v<T> && !std::is_abstract_v<T>;
