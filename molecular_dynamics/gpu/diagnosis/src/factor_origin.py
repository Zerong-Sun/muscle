"""Extend the global momentum control and the corrected position path separately."""
from trace_origin import PILOT, batch


if __name__=='__main__':
    for seed in PILOT:
        batch('factor',['cm100'],[seed],1000)
        batch('factor',['bond'],[seed],500)
