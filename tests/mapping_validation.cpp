#include <array>
#include <limits>

#include "Grid/AxisMapping.h"

template<double... Values>
struct ProbeEdges final : TableGenerator<ProbeEdges<Values...>, sizeof...(Values)>
{
    [[nodiscard]] static consteval std::array<double, sizeof...(Values)> makeCoordinates() noexcept
    {
        return {Values...};
    }
};

using FoldbackEdges = ProbeEdges<0.0, 1.0, 0.0>;
using NonFiniteEdges = ProbeEdges<0.0, 1.0, std::numeric_limits<double>::infinity()>;
static_assert(ValueObject<FoldbackEdges> && ValueObject<NonFiniteEdges>);
static_assert(TableMapping<FoldbackEdges>{}.at(2) == 0.0);
static_assert(TableMapping<NonFiniteEdges>{}.at(2) == std::numeric_limits<double>::infinity());

#if defined(PROBE_FOLDBACK)
static_assert(sizeof(NonLinearMapping<FoldbackEdges>) > 0);
#elif defined(PROBE_NONFINITE)
static_assert(sizeof(NonLinearMapping<NonFiniteEdges>) > 0);
#endif
