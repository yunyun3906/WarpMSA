# Source provenance

This inventory accompanies the Linux research preview. The project license is [GPL-3.0-only](../LICENSE). See [NOTICE](../NOTICE.md) for credits, references and the upstream licenses.

| Material | Origin and use |
|---|---|
| Exact alignment conventions | [FAMSA 2.8.22](https://github.com/refresh-bio/FAMSA/tree/5101541c951892ab5dac63c26a91ae89c2d67119), default single-linkage path. The upstream implementation was consulted. |
| CUDA tree implementation | [Device kernels](../src/prim_device.cu) and [key definitions](../src/prim_device.h) continue the project's earlier GPL-3.0-only CUDA Prim implementation. |
| Substitution scores | The [offline generator](../tools/rebuild.py) reconstructs the exact integer values used in 0.1.0 from a separate decimal archive. [Source hashes and conversion](SCORES.md) document the numerical check against two sources. |
| Accurate HMM | [MUSCLE 5.3](https://github.com/rcedgar/muscle/tree/2cf9d33078c9a85697e38a6f3ad827e6862420df) supplied the model parameters. [emissions.hpp](../src/emissions.hpp) contains joint probabilities and [posterior.hpp](../src/posterior.hpp) contains transition constants. |
| Build dependencies | The host toolchain, zlib, optional OpenMP and optional CUDA toolkit are installed separately. The CUDA target uses the static runtime. This distribution contains source only. |

## Verifying the generated tables

Normal builds use the committed headers and require no reference tool or download. Follow [the score reconstruction procedure](SCORES.md) for the substitution table.

For the joint probabilities, supply the pinned MUSCLE `src/defaulthmmparams.cpp`. The generator checks its digest and creates a new header with exclusive creation. Running a copy in a temporary directory preserves the tracked header.

```bash
work=$(mktemp -d)
mkdir -p "$work/tools" "$work/src"
cp tools/emissions.py "$work/tools/"
python3 "$work/tools/emissions.py" /path/to/muscle/src/defaulthmmparams.cpp
cmp "$work/src/emissions.hpp" src/emissions.hpp
```

The source history and numerical comparisons do not establish permission to relicense third-party material. Keep upstream notices with redistributed source. Binary distribution, including redistribution of the CUDA runtime, requires separate review.
