"""Process-bigraph bridge to msprime (coalescent population-genetic simulation).

``MsprimeCoalescentStep`` drives the genuine ``msprime`` engine: it simulates
ancestry under the coalescent, overlays neutral mutations, and reports standard
population-genetic summary statistics (nucleotide diversity, segregating sites,
Tajima's D, TMRCA, site-frequency spectrum). This is the evolutionary/population
tier the ecosystem lacked — selection/drift/mutation at the population scale, not
a single lineage.
"""
from __future__ import annotations

import msprime
import numpy as np
from process_bigraph import Step


class MsprimeCoalescentStep(Step):
    """Simulate a coalescent genealogy + mutations with real msprime → summary stats.

    Input ports (a sibling demography/selection process may drive these):
      population_size : diploid effective population size Ne.
      mutation_rate   : per-base per-generation mutation rate.

    Outputs: diversity (pi), segregating_sites, num_trees, tajimas_d, tmrca,
    sfs (site-frequency spectrum).
    """

    config_schema = {
        "samples": {"_type": "integer", "_default": 10},
        "population_size": {"_type": "float", "_default": 1000.0},
        "sequence_length": {"_type": "float", "_default": 1e4},
        "recombination_rate": {"_type": "float", "_default": 1e-8},
        "mutation_rate": {"_type": "float", "_default": 1e-8},
        "ploidy": {"_type": "integer", "_default": 2},
        "seed": {"_type": "integer", "_default": 0},
    }

    def inputs(self):
        return {
            "population_size": {"_type": "float", "_units": "dimensionless"},
            "mutation_rate": {"_type": "float", "_units": "1/generation"},
        }

    def outputs(self):
        return {
            "diversity": "float",
            "segregating_sites": "integer",
            "num_trees": "integer",
            "tajimas_d": "float",
            "tmrca": "float",
            "sfs": "list[float]",
        }

    def update(self, state):
        Ne = float(state.get("population_size") or self.config["population_size"])
        mu = float(state.get("mutation_rate") or self.config["mutation_rate"])
        seed = int(self.config["seed"]) or None

        ts = msprime.sim_ancestry(
            samples=int(self.config["samples"]),
            population_size=Ne,
            sequence_length=float(self.config["sequence_length"]),
            recombination_rate=float(self.config["recombination_rate"]),
            ploidy=int(self.config["ploidy"]),
            random_seed=seed,
        )
        mts = msprime.sim_mutations(ts, rate=mu, random_seed=seed)

        try:
            td = float(mts.Tajimas_D())
        except Exception:
            td = float("nan")
        sfs = mts.allele_frequency_spectrum(polarised=True, span_normalise=False)
        tmrca = float(ts.first().tmrca(0, 1)) if ts.num_samples >= 2 else 0.0

        return {
            "diversity": float(mts.diversity()),
            "segregating_sites": int(mts.num_sites),
            "num_trees": int(mts.num_trees),
            "tajimas_d": td,
            "tmrca": tmrca,
            "sfs": [float(x) for x in np.asarray(sfs)],
        }
