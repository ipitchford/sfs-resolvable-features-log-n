"""compare.py OUT EXPECTED -- token-wise comparison of a run against its expected output.
Integers must match exactly; floats within relative 1e-6 (absolute 1e-9); run timings ('12s')
are ignored; floating-point error reports (tokens following 'err' or '/max=') must only be < 1e-11."""
import re, sys
TOK = re.compile(r"-?\d+\.\d+(?:e[-+]?\d+)?|-?\d+e[-+]?\d+|-?\d+")
def norm(line):
    line = re.sub(r"\s\d+s$", "", line.rstrip())          # timing
    errs = [float(x) for x in re.findall(r"(?:err |/max=)([0-9.e+-]+)", line)]
    line = re.sub(r"(err |/max=)[0-9.e+-]+", r"\1<err>", line)
    return line, errs
def main(out, exp):
    A = [l for l in open(out).read().splitlines() if l.strip()]
    E = [l for l in open(exp).read().splitlines() if l.strip()]
    if len(A) != len(E):
        print(f"MISMATCH line count {len(A)} vs {len(E)}"); return 1
    bad = 0
    for i, (a, e) in enumerate(zip(A, E)):
        (a, ea), (e, _) = norm(a), norm(e)
        if any(x >= 1e-11 for x in ea):
            print(f"line {i+1}: error report too large: {ea}"); bad += 1
        ta, te = TOK.findall(a), TOK.findall(e)
        if TOK.sub("#", a) != TOK.sub("#", e) or len(ta) != len(te):
            print(f"line {i+1}: text differs\n  got {a}\n  exp {e}"); bad += 1; continue
        for x, y in zip(ta, te):
            if re.fullmatch(r"-?\d+", x) and re.fullmatch(r"-?\d+", y):
                ok = x == y
            else:
                fx, fy = float(x), float(y); ok = abs(fx - fy) <= max(1e-9, 1e-6 * abs(fy))
            if not ok:
                print(f"line {i+1}: {x} != {y}\n  got {a}\n  exp {e}"); bad += 1; break
    print(("MATCH " if not bad else "DIFFER ") + out)
    return 1 if bad else 0
if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
