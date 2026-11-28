# viva-msprime

A **process-bigraph bridge to [msprime](https://tskit.dev/msprime)** — coalescent
**population-genetic** simulation.

`MsprimeCoalescentStep` drives the genuine `msprime` engine: it simulates ancestry
under the coalescent, overlays neutral mutations, and reports standard
population-genetic summary statistics — nucleotide diversity (π), segregating sites,
Tajima's D, TMRCA, and the site-frequency spectrum. This is the **evolutionary /
population** tier the ecosystem lacked: drift, mutation and recombination at the
population scale, drivable from a sibling demography/selection process via its
`population_size` / `mutation_rate` input ports.

```python
from viva_msprime.core import build_core
from viva_msprime.processes import MsprimeCoalescentStep
core = build_core()
step = MsprimeCoalescentStep(config={"samples": 20, "population_size": 1000.0,
                                     "sequence_length": 5e4, "mutation_rate": 1e-8})
step.update({})   # {"diversity": .., "segregating_sites": .., "tajimas_d": .., "sfs": [...]}
```

## Install
```bash
pip install -e .          # + dev: pip install -e ".[dev]"
```

For **forward-time** selection (Wright–Fisher / SLiM), msprime pairs with SLiM via
`pyslim`; this engine covers the coalescent (neutral + demography) side.
