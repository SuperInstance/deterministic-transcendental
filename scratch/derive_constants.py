from decimal import Decimal, getcontext, ROUND_HALF_EVEN
getcontext().prec = 90

SCALE = Decimal(2) ** 64

consts = {
  "PI": "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068",
  "FRAC_PI_2": "1.570796326794896619231321691639751442098584699687552910487472296153908203143104499314017412671058534",
  "LN2": "0.6931471805599453094172321214581765680755001343602552541206800094933936219696947156058633269964186875",
  "LN10": "2.3025850929940456840179914546843642076011014886287729760333279009675726096773524802359972050895982983",
  "SQRT2": "1.4142135623730950488016887242096980785696718753769480731766797379907324784621070388503875343276415727",
}

def q64(s):
    d = Decimal(s)
    scaled = d * SCALE
    return int(scaled.quantize(Decimal(1), rounding=ROUND_HALF_EVEN))

out = {}
for name, s in consts.items():
    v = q64(s)
    out[name] = v
    print(f"{name}: {v}")

# Cody-Waite second term for FRAC_PI_2
hi = out["FRAC_PI_2"]
frac_pi2 = Decimal(consts["FRAC_PI_2"])
resid = frac_pi2 * SCALE - Decimal(hi)
lo = int((resid * SCALE).quantize(Decimal(1), rounding=ROUND_HALF_EVEN))
out["FRAC_PI_2_LO"] = lo
print("FRAC_PI_2_LO:", lo)

# 1.7 = 17/10 exact rational; round(17*2^64/10)
one7 = int((Decimal(17) * SCALE / Decimal(10)).quantize(Decimal(1), rounding=ROUND_HALF_EVEN))
out["ONE_POINT_SEVEN"] = one7
print("ONE_POINT_SEVEN:", one7)

# sanity: does float(F) reconstruct pi? verify pi bits
import struct
print("pi bits check:", hex(struct.unpack('>Q', struct.pack('>d', 3.141592653589793))[0]))
print("frac_pi_2 bits:", hex(struct.unpack('>Q', struct.pack('>d', 1.5707963267948966))[0]))

# print as Rust i128 literals (decimal, safe)
print("\n--- Rust literals ---")
for k, v in out.items():
    print(f"pub const {k}: i128 = {v}; // 0x{v & ((1<<128)-1):032x}")
