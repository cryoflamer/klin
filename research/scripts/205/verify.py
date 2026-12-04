import itertools
import math

err = 0.0
n = 0
for b, p, q in itertools.product(
    [.7, 1., 1.5, 1.56, 1.8],
    [-.2, -.1, 0, .1, .2],
    [-.25, -.1, 0, .1, .25],
):
    x = q - 2 * math.asin(p)
    l = p + b * math.sin(x)
    r = p
    l1 = (r-l)*(1-2*r*r) - 2*r*math.sqrt(
        (b*b-(r-l)**2)*(1-r*r)
    ) + r
    pp = -l1
    qq = math.asin((l1-r)/b) + 2*math.asin(pp)
    p2 = b*math.sin(q)-p
    q2 = 2*math.asin(p2)-q
    err = max(err, abs(pp-p2), abs(qq-q2))
    n += 1
print(n, err)
