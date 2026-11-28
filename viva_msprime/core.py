"""Register viva-msprime's Steps so ``local:MsprimeCoalescentStep`` resolves."""
from process_bigraph import allocate_core
from viva_msprime.processes import MsprimeCoalescentStep


def build_core(core=None):
    if core is None:
        core = allocate_core()
    core.register_link("MsprimeCoalescentStep", MsprimeCoalescentStep)
    return core
