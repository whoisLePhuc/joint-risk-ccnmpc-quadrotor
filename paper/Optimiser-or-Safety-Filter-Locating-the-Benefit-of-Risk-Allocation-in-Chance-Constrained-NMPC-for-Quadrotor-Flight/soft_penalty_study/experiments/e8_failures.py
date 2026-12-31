"""Fallback and failure counts of IPOPT in the loop: replays E8 flights. Usage: python e8_failures.py <0..299>"""
import sys
import e8_converged as e, ipopt_loop as il
from runner import run_episode
i=int(sys.argv[1]); C=[c for c in e.CONFIGS if c.solver=="ipopt"]
c=C[i%4]; r=run_episode(c,2300+i)
print(c.name,2300+i,r["outcome"],r["t_end_s"],il.STATS,flush=True)
