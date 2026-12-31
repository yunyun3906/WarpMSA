// SPDX-License-Identifier: GPL-3.0-only
#pragma once
// Select only code guaranteed by the compilation target. Baseline x86-64
// and ARM64 builds do not require AVX or a separate vector library.
#if !defined(WARPMSA_NO_PANEL)
#if defined(__AVX512F__)
#define WARPMSA_PANEL "avx512x8"
#elif defined(__aarch64__) || defined(_M_ARM64)
#define WARPMSA_PANEL "neon"
#elif defined(__AVX2__)
#define WARPMSA_PANEL "avx2"
#elif defined(__SSE2__) || defined(_M_X64)
#define WARPMSA_PANEL "sse2"
#endif
#endif
