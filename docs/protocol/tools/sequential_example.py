"""Sequential reading protocol of the README, run line by line (protocol example E19).

Each line is printed after ">>>" and, when it is an expression, followed by its value,
as in an interactive Python session. Run from the repository root with PYTHONPATH=src.
"""

SESSION = '''\
from mcmaster_epg import (SequentialProtocol, sequential_epg, protocol_lod,
                          protocol_detection, stage_detection, stage_probabilities,
                          recorded_epg_bias, reconstruct_record, check_record)
pig = SequentialProtocol(species="ascaris_suum", matrix="pig")
pig.p, pig.factors
r = sequential_epg(1, 3, pig)
round(r.epg), round(r.ci_low, 1), round(r.ci_high, 1), r.recorded_epg
r = sequential_epg("whole_chamber", 5, pig)
round(r.epg), round(r.ci_low, 1), round(r.ci_high, 1), r.recorded_epg
r = sequential_epg(2, 12, pig)
round(r.epg), round(r.ci_low, 1), round(r.ci_high, 1), r.recorded_epg
r = sequential_epg(0, 0, pig)
round(r.epg, 1), round(r.ci_low, 1), round(r.ci_high, 1)
{k: round(v[0], 1) for k, v in protocol_lod(pig).items()}
round(protocol_detection(25, pig), 3), round(stage_detection(25, pig)["two_grids"], 3)
{k: round(float(v), 3) for k, v in stage_probabilities(25, pig).items()}
recorded_epg_bias([10, 25, 50, 100], pig).round(2)
b = reconstruct_record(150, pig)
b.stage, b.count, round(b.weight, 3)
check_record(1160, pig).flags
c = check_record(180, pig)
c.flags, round(c.best.p_grids_zero, 4)
'''


def statements(session):
    """Lines of the session; an indented line continues the statement above it."""
    block = []
    for line in session.splitlines():
        if block and not line[:1].isspace():
            yield block
            block = []
        block.append(line)
    if block:
        yield block


def run(session):
    namespace = {}
    for block in statements(session):
        print("\n".join((">>> " if i == 0 else "... ") + s for i, s in enumerate(block)))
        source = "\n".join(block)
        try:
            code = compile(source, "<protocol>", "eval")
        except SyntaxError:
            exec(compile(source, "<protocol>", "exec"), namespace)
        else:
            value = eval(code, namespace)
            if value is not None:
                print(repr(value))


if __name__ == "__main__":
    run(SESSION)
