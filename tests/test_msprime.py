"""Real tests: genuine msprime coalescent simulations (no mocks)."""
from process_bigraph import Step, allocate_core
from viva_msprime.core import build_core
from viva_msprime.processes import MsprimeCoalescentStep


def test_discoverable():
    assert issubclass(MsprimeCoalescentStep, Step)
    assert build_core(allocate_core()) is not None


def test_real_coalescent_summary_stats():
    step = MsprimeCoalescentStep(config={
        "samples": 20, "population_size": 1000.0, "sequence_length": 5e4,
        "recombination_rate": 1e-8, "mutation_rate": 1e-8, "seed": 7,
    }, core=allocate_core())
    out = step.update({})
    assert out["segregating_sites"] >= 0
    assert out["num_trees"] >= 1
    assert out["diversity"] >= 0.0
    assert isinstance(out["sfs"], list) and len(out["sfs"]) > 0


def test_mutation_rate_input_drives_more_variation():
    """Behavioral check: higher mutation rate -> more segregating sites (real coalescent)."""
    lo = MsprimeCoalescentStep(config={"samples": 20, "population_size": 1000.0,
                                       "sequence_length": 1e5, "seed": 3}, core=allocate_core())
    hi = MsprimeCoalescentStep(config={"samples": 20, "population_size": 1000.0,
                                       "sequence_length": 1e5, "seed": 3}, core=allocate_core())
    s_lo = lo.update({"mutation_rate": 1e-9})["segregating_sites"]
    s_hi = hi.update({"mutation_rate": 1e-7})["segregating_sites"]
    assert s_hi > s_lo, f"expected more sites at higher mu: {s_lo} vs {s_hi}"


if __name__ == "__main__":
    test_real_coalescent_summary_stats(); test_mutation_rate_input_drives_more_variation()
    print("OK")
