"""Share p of the chamber's eggs on the two grids, Toxocara canis in dog faeces
(protocol example E24, figure "variant-model").

p is derived from the built-in profiles of the two grids and the whole chamber,
p = (f_whole / f_grids) x (r_grids / r_whole). Each line is printed after ">>>" and,
when it is an expression, followed by its value, as in an interactive Python session.
Run from the repository root with PYTHONPATH=src.
"""

from sequential_example import run

SESSION = '''\
from mcmaster_epg import SequentialProtocol
dog = SequentialProtocol(species="toxocara_canis", matrix="dog")
dog.p, dog.factors
'''


if __name__ == "__main__":
    run(SESSION)
