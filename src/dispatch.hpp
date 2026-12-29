// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <cstdint>
namespace exact {
// Device selection receives no sequence text, ordering, label, or pathname.
struct Shape {
    uint64_t count, longest, letters, words;
    constexpr long double estimate() const {
        return static_cast<long double>(letters)*words/2;
    }
};
constexpr bool prefer_device(Shape x,bool panelISA) noexcept {
    if(x.count<4096 || x.count>4194303 || x.longest>2304) return false;
    const auto storage=((x.count+6)/8)*21*((x.longest+63)/64)*64;
    const bool panel=panelISA && x.longest<=1024 && storage<=(64ull<<20);
    return !panel || x.estimate()>=10000000000.L;
}
}
