# Independent 100-digit oracle: checks that the crate's Q64.64 interval hulls
# [lo_q64, hi_q64] provably enclose the TRUE value, using Python decimal arbitrary
# precision (independent of the crate's i128 fixed-point code and of libm).
from decimal import Decimal, getcontext, ROUND_HALF_EVEN, ROUND_FLOOR
getcontext().prec = 120

PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196")
LN2 = Decimal("0.69314718055994530941723212145817656807550013436025525412068000949339362196969471560586332699641868754200148102057068573368552023575813055703267075163507596193072757082837143519030703862389167347112335")
TWO = Decimal(2)

def sin_dec(x):
    two_pi = TWO * PI
    k = (x / two_pi).to_integral_value(rounding=ROUND_FLOOR)
    r = x - k * two_pi
    term = r; s = r; rsq = r * r
    for n in range(1, 70):
        term = -term * rsq / Decimal((2*n) * (2*n+1))
        s += term
    return s

def cos_dec(x):
    two_pi = TWO * PI
    k = (x / two_pi).to_integral_value(rounding=ROUND_FLOOR)
    r = x - k * two_pi
    s = Decimal(1); term = Decimal(1); rsq = r * r
    for n in range(1, 70):
        term = -term * rsq / Decimal((2*n-1) * (2*n))
        s += term
    return s

def exp_dec(x):
    k = (x / LN2).to_integral_value(rounding=ROUND_HALF_EVEN)
    r = x - k * LN2
    s = Decimal(1); term = Decimal(1)
    for n in range(1, 70):
        term = term * r / n
        s += term
    return s * (TWO ** int(k))

def ln_dec(x):
    m = x; s = 0
    while m >= TWO:
        m /= TWO; s += 1
    while m < Decimal(1):
        m *= TWO; s -= 1
    u = (m - 1) / (m + 1)
    term = u; at = u; usq = u * u
    for n in range(1, 200):
        term *= usq
        at += term / Decimal(2*n + 1)
    return TWO * at + s * LN2

SCALE = Decimal(2) ** 64
funcs = {"sin": sin_dec, "cos": cos_dec, "exp": exp_dec, "ln": ln_dec}

bad = 0
per_fn = {}
worst = None
for line in open("scratch/intervals.txt"):
    parts = line.split()
    fn, x_s, lo_s, hi_s = parts[0], parts[1], parts[2], parts[3]
    x = Decimal(float(x_s))          # exact f64 value
    lo = Decimal(int(lo_s)) / SCALE
    hi = Decimal(int(hi_s)) / SCALE
    truth = funcs[fn](x)
    if not (lo <= truth <= hi):
        bad += 1
        if bad <= 5:
            print(f"VIOLATION {fn} x={x_s}: lo={lo} truth={truth} hi={hi}")
    width = hi - lo
    # distance from center, normalized by half-width (0 = centered, 1 = exactly at edge)
    if width > 0:
        frac = abs((truth - (lo + hi) / 2) / (width / 2))
        if fn not in per_fn or frac > per_fn[fn]:
            per_fn[fn] = frac
        if worst is None or frac > worst[0]:
            worst = (frac, fn, x_s)
print(f"checked {sum(1 for _ in open('scratch/intervals.txt'))} lines; violations: {bad}")
for fn in sorted(per_fn):
    print(f"  {fn}: worst |truth-center|/(halfwidth) = {float(per_fn[fn]):.3e}  (0=centered, 1=at edge)")
if worst is not None:
    print(f"global worst {float(worst[0]):.3e} at {worst[1]} x={worst[2]}")
print("ORACLE OK" if bad == 0 else "ORACLE FAILED")
