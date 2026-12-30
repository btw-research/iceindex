# Iceindex credits and terms

Nick Oak is the author of [Iceindex](https://github.com/btw-research/iceindex). OpenAI Codex assisted with engineering, experiments, verification and writing. This research software has not been peer reviewed.

## Software

Nick Oak’s original software is source-available under the [PolyForm Noncommercial License 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0). The complete terms are in `LICENSE`. This covers the original C++ and Python implementations, build files, tests, examples, scripts and code snippets in the documentation.

The license permits noncommercial purposes. It also permits use by any charitable organization, educational institution, public research organization, public safety or health organization, environmental protection organization or government institution regardless of the source of funding or obligations resulting from the funding.

The patent grant covers claims the licensor can license, or becomes able to license, that use of the software would infringe. The patent defense, distribution, notices and other license conditions apply. When distributing software, pass on the license text or its URL and any required notices.

For commercial software use outside those permissions, post a public, non-confidential request to connect through [Iceindex issues](https://github.com/btw-research/iceindex/issues). Keep confidential details out of the issue.

## Writing

Nick Oak’s original exposition is licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Sharing and adaptation, including commercial reuse, are allowed. Credit Nick Oak and Iceindex, link to the source and license, and indicate changes. Embedded code follows the software terms.

The [paired timings](evidence/paired.csv) are measurements from the
included driver. No exclusive rights are asserted in the timing facts.
Credit Iceindex and the water generator when quoting this comparison.

## Geometry, methods and dependencies

- Masakazu Matsumoto’s [GenIce3](https://github.com/genice-dev/GenIce3) supplies the 1h cell, molecular geometry and GROMACS exporter. The integer fixtures contain sorted oxygen pairs and periodic image shifts. The signed permutations connect these pairs to the counting algorithm. [geometry.py](tests/geometry.py) recreates both from GenIce3 3.1.3. Earlier geometry checks also used [GenIce2](https://pypi.org/project/genice2/2.2.13.3/). Both projects use the MIT license. See [GenIce3 terms](src/iceindex/notices/genice3.txt) and [GenIce2 terms](src/iceindex/notices/genice2.txt). The exporter constructs local templates on the user’s machine.
- The seed replay code follows the ordered cycle partition, dipole search and updates of Masakazu Matsumoto’s [genice-core 1.6.1](https://github.com/genice-dev/genice-core/tree/a3c6a8709f349b9dc39667c911eb6bdc8c04ad55). See the [algorithm paper](https://doi.org/10.1063/5.0198056) and [MIT terms](src/iceindex/notices/core.txt). The native implementation depends on the ordering conventions of the pinned client.
- The [NetworkX](https://github.com/networkx/networkx) developers, including Aric Hagberg, Dan Schult and Pieter Swart, provide graph traversal and ordering conventions under a BSD license. The optional client installs NetworkX separately. The [upstream notice](src/iceindex/notices/networkx.txt) preserves the credit for these conventions. [NumPy](https://github.com/numpy/numpy) supplies array operations, the random bit generator interface and legacy sampling conventions. Its [BSD notice](src/iceindex/notices/numpy.txt) accompanies the software.
- The wheel includes these five text notices under `iceindex/notices/`. The build also copies the copyright and BSD license from the installed [pybind11](https://github.com/pybind/pybind11) headers by Wenzel Jakob and contributors into `iceindex/LICENSE.pybind11`. Keep these notices with binary distributions.
- The standalone table generator and builds without native 128-bit integers use [Boost.Multiprecision](https://www.boost.org/libs/multiprecision/) under the [Boost Software License 1.0](https://www.boost.org/LICENSE_1_0.txt). Python, Boost, pytest, CMake, scikit-build-core, the compiler and any OpenMP runtime are acquired separately. Their own terms govern them, including upstream material incorporated by compilation.
- Iceindex computes the population tables with [sectors.cpp](src/sectors.cpp). [Morrison et al.](https://doi.org/10.1021/jp963277n) reported the 16-water totals of 2,970 and 380. See also [bilayer transfer matrices](https://doi.org/10.1103/PhysRevB.110.195414), [Chen and Ran on boundary identifications](https://arxiv.org/abs/2608.07613) and [Tohidi Nafe and Madarász, equation 8](https://doi.org/10.1038/s41524-026-01998-y) for the scaled variance convention.

Third-party rights and any licenses already granted for earlier copies remain in force. The upstream projects have not endorsed Iceindex or its measurements.
