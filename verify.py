#!/usr/bin/env python3
"""Finite checks for the half-Ruelle bound with neutral center. Python 3 standard library only.

No file reads, networking, randomness, or external commands. All pass/fail
tests are exact over Q or Q[i]. Floating logs are printed for orientation.
This is not a proof of the analytic estimates or of the entropy theorem.
"""
from fractions import Fraction as F
from itertools import product
from math import log
from collections import Counter

checks = Counter()


def test(name, ok):
    if not ok:
        raise AssertionError(name + " failed after " + str(checks[name]) + " successes")
    checks[name] += 1


class Z:
    """Gaussian rational."""
    __slots__ = ("x", "y")

    def __init__(self, x=0, y=0):
        self.x, self.y = F(x), F(y)

    def __add__(self, b):
        if isinstance(b, Z):
            return Z(self.x + b.x, self.y + b.y)
        return Z(self.x + b, self.y)

    __radd__ = __add__

    def __neg__(self):
        return Z(-self.x, -self.y)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, Z):
            return Z(self.x*b.x - self.y*b.y, self.x*b.y + self.y*b.x)
        return Z(self.x*b, self.y*b)

    __rmul__ = __mul__

    def conjugate(self):
        return Z(self.x, -self.y)

    def sq(self):
        return self.x*self.x + self.y*self.y

    def __truediv__(self, b):
        if isinstance(b, Z):
            return self * b.conjugate() / b.sq()
        return Z(self.x/b, self.y/b)

    def __rtruediv__(self, b):
        return self.conjugate() * b / self.sq()

    def __bool__(self):
        return bool(self.x or self.y)

    def __eq__(self, b):
        return not (self - b)

    def __repr__(self):
        return f"({self.x}+i*{self.y})"


I = Z(0, 1)


def sq(x):
    return x.sq() if isinstance(x, Z) else x*x


def mat(*rows):
    return tuple(tuple(x if isinstance(x, Z) else F(x) for x in r) for r in rows)


def zero(m, n):
    return ((F(0),)*n,)*m


def eye(n):
    return mat(*([i == j for j in range(n)] for i in range(n)))


def tr(a):
    return tuple(zip(*a))


def conj(a):
    return tuple(tuple(x.conjugate() for x in row) for row in a)


def times(c, a):
    return tuple(tuple(c*x for x in r) for r in a)


def plus(a, b):
    assert len(a) == len(b) and len(a[0]) == len(b[0])
    return tuple(tuple(x+y for x, y in zip(r, s)) for r, s in zip(a, b))


def minus(a, b):
    return plus(a, times(-1, b))


def mul(a, *tail):
    for b in tail:
        assert len(a[0]) == len(b)
        bt = tr(b)
        a = tuple(tuple(sum((x*y for x, y in zip(r, c) if x and y), F(0))
                        for c in bt) for r in a)
    return a


def block(a, b, c, d):
    assert len(a) == len(b) and len(c) == len(d)
    return tuple(x+y for x, y in zip(a, b)) + tuple(x+y for x, y in zip(c, d))


def diag(a, b):
    return block(a, zero(len(a), len(b[0])), zero(len(b), len(a[0])), b)


def parts(a):
    m = len(a)//2
    return tuple(tuple(row[j:j+m] for row in a[i:i+m])
                 for i in (0, m) for j in (0, m))


def elim(a, inverse):
    n = len(a)
    assert all(len(row) == n for row in a)
    buf = [list(row) for row in a]
    if inverse:
        for row, e in zip(buf, eye(n)):
            row.extend(e)
    value = F(1)
    for j in range(n):
        pivot = next((i for i in range(j, n) if buf[i][j]), None)
        if pivot is None:
            if inverse:
                raise ArithmeticError("singular matrix")
            return F(0)
        if pivot != j:
            buf[pivot], buf[j] = buf[j], buf[pivot]
            value = -value
        u = buf[j][j]
        value *= u
        buf[j] = [x/u for x in buf[j]]
        for i in range(0 if inverse else j+1, n):
            if i != j and buf[i][j]:
                s = buf[i][j]
                buf[i] = [x-s*y for x, y in zip(buf[i], buf[j])]
    if inverse:
        return tuple(tuple(r[n:]) for r in buf)
    return value


def inv(a):
    return elim(a, True)


def det(a):
    return elim(a, False)


def power(a, n):
    out = eye(len(a))
    if n < 0:
        a, n = inv(a), -n
    while n:
        if n & 1:
            out = mul(out, a)
        a = mul(a, a)
        n >>= 1
    return out


def column(*x):
    return tr(mat(x))


def frob2(a):
    return sum(sq(x) for row in a for x in row)


# In the first tests the order is (q,t,p,s), positions before momenta.
Id, O, One = eye(2), zero(2, 2), eye(4)
J = block(O, Id, times(-1, Id), O)
D0 = mat([2,0,1,0], [0,1,0,1], [1,0,1,0], [0,0,0,1])
Sx = mat([0,1], [1,0])
rot = mat([F(3,5),-F(4,5)], [F(4,5),F(3,5)])


def upper(s):
    return block(Id, s, O, Id)


def lower(s):
    return block(Id, O, s, Id)


frames = (One, upper(Sx), diag(rot, rot),
          mul(J, lower(times(F(1,2), Sx))),
          mul(lower(Sx), upper(times(F(-1,3), Sx)), diag(tr(rot), tr(rot))),
          mat([2,0,0,0], [0,1,0,0], [0,0,F(1,2),0], [0,0,0,1]),
          mul(upper(times(F(2,3), Sx)), J, diag(rot, rot)))


def S(i):
    return frames[i % len(frames)]


def segment(i, j):
    return mul(S(j), power(D0, j-i), inv(S(i)))


def C(m):
    return plus(One, mul(m, tr(m)))


def vol4(m):
    # Fourth power of the normalized coherent amplitude, d=2.
    return F(16)/det(C(m))


def P(m):
    a, b, c, d = parts(m)
    return times(F(1,2), plus(plus(a, d), times(I, minus(c, b))))


def projector(m):
    w = m + One
    return mul(w, inv(mul(tr(w), w)), tr(w))


def coherent_hessian(m):
    # Graph gauge in output/input order. Changing the phase convention
    # conjugates this entire Hessian and leaves the tests unchanged.
    pi = projector(m)
    normal = minus(eye(8), pi)
    omega = diag(J, times(-1, J))
    cross = mul(pi, omega, normal)
    return minus(normal, times(I/2, plus(cross, tr(cross))))


def check_composition(a, b):
    # Integrate over the middle variable and compare to direct composition.
    a00, a01, a10, a11 = parts(coherent_hessian(a))
    b00, b01, b10, b11 = parts(coherent_hessian(b))
    middle = plus(b11, a00)
    link = b01 + a10
    test("complex graph symmetry", tr(link) == tuple(u+v for u,v in zip(b10,a01)))
    new = minus(diag(b00, a11), mul(link, inv(middle), tr(link)))
    ba = mul(b, a)
    test("complex Gaussian Schur complement", new == coherent_hessian(ba))
    test("composition normalization", vol4(a)*vol4(b) == vol4(ba)*sq(det(middle)))


def gaussian_checks():
    for m in frames+(D0,):
        test("symplectic frames", mul(tr(m), J, m) == J and det(m) == 1)
        test("frame norm bound", max(frob2(m), frob2(inv(m))) <= 16)
    # One relevant real polarization really is singular.
    test("singular position projection", det(parts(segment(0,1))[1]) == 0)
    for start in (0, 2, 5):
        m = One
        for j in range(start, start+27):
            factor = segment(j, j+1)
            if (j-start) in {0, 1, 2, 5, 11, 18, 26}:
                check_composition(m, factor)
            m = mul(factor, m)
            test("moving-frame telescope", m == segment(start, j+1))
            test("complex determinant", sq(det(P(m)))*vol4(m) == 1)
            pi = projector(m)
            test("normal distance Hessian",
                 minus(One, parts(pi)[0]) == inv(C(m)) and mul(pi,pi) == pi)
            test("symplectic segment", mul(tr(m), J, m) == J)


def ratio4(blocks):
    m, v = One, zero(4,4)
    prod = F(1)
    for b in blocks:
        m = mul(b,m)
        v = plus(C(b), mul(b,v,tr(b)))
        prod *= vol4(b)
    tail, other = One, One
    for b in reversed(blocks):
        tail = mul(tail,b)
        other = plus(other,times(2,mul(tail,tr(tail))))
    other = minus(other,mul(m,tr(m)))
    test("noise covariance telescope", other == v and tail == m)
    rr = 2**(8*len(blocks))/(det(v)**2 * prod * vol4(m))
    test("absolute integral ratio", rr >= 1 and (len(blocks) != 1 or rr == 1))
    return rr


def log_ratio_per_step(rr, n):
    return (log(rr.numerator)-log(rr.denominator))/(4*n)


def absolute_checks():
    test("one-step amplitude", vol4(D0) == F(16,45))
    print("Illustrative log(R)/n, identity frames")
    print("   n       all steps     sqrt(n) blocks    one block")
    for t in (2,4,6,8,12,16):
        n = t*t
        rr = ratio4([D0]*n)
        mid = ratio4([power(D0,t)]*t)
        one = ratio4([power(D0,n)])
        test("integrated vs resolved", rr > mid > one == 1)
        # With identity frames V uses weights 1 at endpoints, 2 inside.
        # Check the unweighted shear sum separately.
        w = mat([n+1+F(n*(n+1)*(2*n+1),6), F(n*(n+1),2)],
                [F(n*(n+1),2), n+1])
        test("shear determinant", det(w) == (n+1)**2*(1+F(n*(n+2),12)))
        print("%4d      %10.6f      %10.6f       %10.6f" %
              ((n,)+tuple(log_ratio_per_step(u,n) for u in (rr,mid,one))))
    for lengths in ([1,1], [1,2,1,3], [5,7,4], [8,3,5,2,11]):
        bs, i = [], 0
        for length in lengths:
            bs.append(segment(i,i+length))
            i += length
        test("mixed-frame strict loss", ratio4(bs) > 1)


def graph(m):
    a,b,c,d = parts(m)
    z = mul(plus(c,times(I,d)),inv(plus(a,times(I,b))))
    im = mat(*[[v.y if isinstance(v,Z) else F(0) for v in row] for row in z])
    test("positive graph", tr(z) == z and im[0][0] > 0 and det(im) > 0)
    return z


def affine(m,z,x):
    w = mul(m,x)
    return minus(w[2:],mul(z,w[:2]))


def moment(m,c,indices):
    if not indices:
        return F(1)
    i = indices[0]
    rest = indices[1:]
    out = m[i][0]*moment(m,c,rest)
    for k,j in enumerate(rest):
        out += c[i][j]*moment(m,c,rest[:k]+rest[k+1:])
    return out


def cubic_checks():
    # The units of position are sqrt(h), hence covariance D_*^{-1}.
    x = column(F(1,3),F(-1,4),F(1,5),F(1,7))
    y = column(F(1,6),F(1,2),F(1,3),F(-1,5))
    zeros = zero(2,1)
    nonzero = 0
    L = 4  # certified by the Frobenius bounds above
    for n in (1,2,5,11,24,49,97):
        for j in sorted({0,n//4,n//2,(3*n)//4,n}):
            left,right = segment(0,j),segment(n,j)
            zl,zr = graph(left),conj(graph(right))
            delta = minus(zl,zr)
            dinv = inv(times(-I,delta))
            # The Frobenius square in two dimensions is <= 2||.||^2.
            hbound = 2*L**2 + L**4*(n+3)**2
            test("inverse Hessian bound", frob2(dinv) <= 2*hbound*hbound)
            al,ar = affine(left,zl,x),affine(right,zr,y)
            m = mul(inv(delta),minus(ar,al))
            p = plus(mul(zl,m),al)
            test("affine endpoint matching", p == plus(mul(zr,m),ar))
            w = m+p
            u,v = mul(inv(left),w),mul(inv(right),w)
            test("affine preimage bound", frob2(u)+frob2(v) <= 2*(frob2(x)+frob2(y)))
            test("interface mean bound",
                 frob2(w) <= 2*L**4*(1+n)**2*(frob2(x)+frob2(y)))
            # Polynomial v_0^2 v_1. The ordered Wick recursion should give
            # the same contraction in all three orderings.
            aa,bb,cc = dinv[0][0],dinv[0][1],dinv[1][1]
            a,b = m[0][0],m[1][0]
            first = a*a*b + b*aa + 2*a*bb
            nonzero += int(bool(first))
            for inds in ((0,0,1),(0,1,0),(1,0,0)):
                test("first cubic contraction", moment(m,dinv,inds) == first)
                test("odd centered contraction", not moment(zeros,dinv,inds))
            second = 3*aa*aa*cc + 12*aa*bb*bb
            test("centered sixth moment", moment(zeros,dinv,(0,0,1)*2) == second)
            # Independent expansion about the nonzero mean.
            raw6 = ((a*a*a*a + 6*a*a*aa + 3*aa*aa)*(b*b+cc)
                    + 8*b*bb*(a*a*a+3*a*aa) + 12*bb*bb*(a*a+aa))
            test("displaced sixth moment", moment(m,dinv,(0,0,1)*2) == raw6)
    test("nontrivial displaced contraction", nonzero > 0)


# Now use (q,p,t,s) for the coupled torus map. Work where the cutoff equals one.
J2 = mat([0,1],[-1,0])
J4 = diag(J2,J2)
A = mat([2,1],[1,1])
eps = F(1,2**15)


def derivative(q,s):
    k,b = 2*eps*s,2*eps*q
    a = mat([2+k,1,0,b], [1+k,1,0,b], [-b,0,1,1], [0,0,0,1])
    test("symplectic cubic derivative", mul(tr(a),J4,a) == J4)
    return a


def coupled_checks():
    halfwidth = F(3,8)
    smear = 3*F(1,32)
    test("cutoff margins", (halfwidth-smear,halfwidth+smear)==(F(9,32),F(15,32)))
    potential_bound = eps*(2+2*32+F(32**2,4))/2
    test("cutoff derivative budget", potential_bound == 161*eps < F(1,200))
    error = 3*potential_bound
    test("slope cone margin", F(5,2)-F(3,2)*error>2 and F(1,5)+F(3,2)*error<1)
    for s in (F(-1,8), F(0), F(1,8)):
        base,_,_,center = parts(derivative(F(0),s))
        test("trace varying with s", base[0][0]+base[1][1] == 3+2*eps*s)
        test("unit determinant", det(base) == 1)
        for t in (-100,-9,0,5,100):
            test("invariant-torus neutral derivative", power(center,t) == mat([1,t],[0,1]))
    # Actual base two-cycle at s=0, where q is +/- 1/5 and p is +/- 2/5.
    # Take the cutoff identically one on the central square of radius 1/4.
    q0 = F(1,5)
    x = column(q0,2*q0)
    test("two-cycle", plus(mul(A,x),x) == column(1,1))
    b = column(2*eps*q0,2*eps*q0)
    w = times(-1,mul(inv(plus(A,Id)),b))
    test("nonzero center correction", frob2(w)>0)
    def center_frame(i):
        u = times((-1 if i % 2 else 1),w)
        return mat([0,u[0][0]],[0,u[1][0]],[1,0],[0,1])
    alpha = 1-2*eps*q0*w[0][0]
    z = center_frame(0)
    for sign in (-1,1):
        prod = One
        for length in range(1,33):
            i = length-1 if sign>0 else -length
            step = derivative(q0*(-1 if i % 2 else 1),F(0))
            prod = mul(step if sign>0 else inv(step), prod)
            rhs = mul(center_frame(sign*length),mat([1,sign*length*alpha],[0,1]))
            test("two-cycle center graph, both directions", mul(prod,z) == rhs)


def check_endpoint(edges, direction, k_unstable=1, weight=32):
    # At the final point the first k_unstable coordinates stay fixed.
    dim = len(edges[0])
    n = len(edges)
    axes = [(j,a) for j in range(1,n+1) for a in range(dim) if j<n or a>=k_unstable]
    reverse = [inv(m) for m in edges]
    r = []
    for j,a in axes:
        row = []
        for k,b in axes:
            x = F(j==k and a==b)
            if a<k_unstable and k==j+1:
                x -= reverse[j][a][b]
            if a>=k_unstable and k==j-1:
                x -= edges[j-1][a][b]
            row.append(x)
        r.append(row)
    r = mat(*r)
    scaled = mat(*[[x * F(weight)**(k-j) for x,(k,b) in zip(row,axes)]
                   for (j,a),row in zip(axes,r)])
    test(direction+" Schur dimensions", len(axes)==dim*n-k_unstable)
    test(direction+" Schur rows", all(sum(map(abs,row)) <= F(1,2)
                                      for row in minus(scaled,eye(len(axes)))))
    test(direction+" Schur determinant", det(scaled)==det(r) and
         abs(det(r))>=F(1,2**len(axes)))


def geometry_checks():
    # Divide omega and the metric by 2*pi. Columns of -J4 represent
    # the complex structure in the order (q,p,t,s).
    complex_structure = times(-1,J4)
    form = times(2,J4)
    test("complex structure",power(complex_structure,2)==times(-1,One))
    test("positive Kahler metric",mul(form,complex_structure)==times(2,One))
    test("integral periods",
         [form[i][j] for i in range(4) for j in range(i+1,4)]==[2,0,0,0,0,2])
    test("Chern volume",form[0][1]*form[2][3]-form[0][2]*form[1][3]
         +form[0][3]*form[1][2]==4)
    # The lattice cocycle defect in turns is a^t J4 b. Testing basis
    # pairs suffices for this bilinear expression.
    linear = diag(A,mat([1,1],[0,1]))
    for a,b in product(One,repeat=2):
        x,y = column(*a),column(*b)
        phase = mul(tr(x),J4,y)[0][0]
        test("lattice phase integral",phase.denominator==1)
        test("linear lift pairing",mul(tr(mul(linear,x)),J4,linear,y)[0][0]==phase)


def multirate_checks():
    # A local real symplectic model with unstable rates log(4), log(2).
    # Use moving frames on the two-dimensional unstable space. These
    # rational matrices describe derivatives, not lattice automorphisms.
    shear = mat([1,1],[0,1])
    frame = (Id, shear, rot, tr(shear))
    symp = diag(J,J2)
    swap = diag(block(O,Id,Id,O),Id)
    for q in (12,16,24):
        edges = []
        for j in range(4):
            u = mul(frame[(j+1)%4],mat([4**q,0],[0,2**q]),inv(frame[j]))
            m = diag(diag(u,tr(inv(u))),power(shear,q))
            test("two rates symplectic",mul(tr(m),symp,m)==symp)
            test("two rates unstable volume",det(u)==8**q)
            # a(m)^4 = 2^6 / det(I + m m^t) in real dimension six.
            test("two rates amplitude bound",
                 det(plus(eye(6),mul(m,tr(m))))>=det(u)**2)
            edges.append(m)
        back = [mul(swap,inv(m),swap) for m in reversed(edges)]
        for length in (1,2,4):
            check_endpoint(edges[:length],"two rates forward",2,64)
            check_endpoint(back[:length],"two rates backward",2,64)


def mixed_checks():
    # DF in nearly adapted fixed rational coordinates. Six iterates per
    # edge. Actual short trajectories remain in the pure cubic region.
    r = F(17711,28657)
    change = diag(mat([1,-r],[r,1]),Id)
    for length in (2,3,5,8):
        q,p,s = F(1,10**27), F(0), F(1,2**20)
        edges = []
        for j in range(length):
            a = One
            for _ in range(6):
                test("cutoff core", abs(q)<F(1,4) and abs(s)<F(1,4))
                a = mul(derivative(q,s),a)
                p += 2*eps*q*s
                q,p = 2*q+p,q+p
            edges.append(mul(inv(change),a,change))
        swap = diag(mat([0,1],[1,0]),Id)
        back = [mul(swap,inv(a),swap) for a in reversed(edges)]
        for sample in (1,length):
            check_endpoint(edges[:sample],"forward")
            check_endpoint(back[:sample],"backward")
        size = 4*(length-1)
        R = [list(row) for row in eye(size)]
        for j in range(1,length):
            if j<length-1:
                R[4*(j-1)][4*j:4*(j+1)] = [-v for v in inv(edges[j])[0]]
            if j>1:
                for k in (1,2,3):
                    R[4*(j-1)+k][4*(j-2):4*(j-1)] = [-v for v in edges[j-1][k]]
        R = mat(*R)
        # Similarity by diag(32^{-j}); certify a row norm directly.
        scaled = mat(*[[v*F(32)**(k//4-i//4) for k,v in enumerate(row)]
                       for i,row in enumerate(R)])
        off = minus(scaled,eye(size))
        test("mixed weighted rows", all(sum(map(abs,row)) <= F(1,2) for row in off))
        d = det(R)
        test("weighted determinant unchanged", det(scaled) == d)
        test("mixed determinant lower bound", abs(d) >= F(1,2**size))
        test("mixed solve", mul(inv(R),R) == eye(size))


def scalar(a):
    assert len(a)==len(a[0])==1
    return a[0][0]


def psd2(a):
    def nn(x):
        return (not x.y and x.x>=0) if isinstance(x,Z) else x >= 0
    return tr(conj(a)) == a and nn(a[0][0]) and nn(a[1][1]) and nn(det(a))


def strip_checks():
    # Noncommuting POVM with rational entries and an arbitrary unit input.
    q0 = times(F(1,2), mat([1,0],[0,0]))
    q1 = times(F(1,4), mat([1,1],[1,1]))
    obs = (q0,q1,minus(Id,plus(q0,q1)))
    test("positive resolution", all(psd2(x) for x in obs) and
         plus(plus(obs[0],obs[1]),obs[2]) == Id and mul(q0,q1) != mul(q1,q0))
    v = column(F(5,13),F(12,13))
    w = rot
    scores = (-3,1,2)
    pi = (F(1,2), F(1,3), F(1,6))
    score = zero(2,2)
    for i in range(3):
        score = plus(score,times(scores[i],obs[i]))
    for a in (Z(1),I,Z(F(3,5),F(4,5)),Z(F(-5,13),F(12,13))):
        test("unit phase", sq(a)==1)
        b = zero(2,2)
        for i in range(3):
            f = Z(1)
            for _ in range(abs(scores[i])):
                f = f*(a if scores[i]>0 else a.conjugate())
            b = plus(b,times(f,obs[i]))
        test("imaginary boundary contraction", psd2(minus(Id,mul(tr(conj(b)),b))))
    letters = [mul(w,b) for b in obs]
    # Sum the word coefficients exactly once per length.
    last = [(v, 0, F(1))]
    derivative = F(0)
    orbit = v
    for length in range(1,7):
        derivative += scalar(mul(tr(orbit),score,orbit))
        orbit = mul(w,orbit)
        last = [(mul(letters[i],u), s+scores[i], p*pi[i])
                for u,s,p in last for i in range(3)]
        coeffs = [(scalar(mul(tr(orbit),u)),s,p) for u,s,p in last]
        test("exact strip value",sum(a for a,s,p in coeffs)==1)
        test("exact strip derivative",sum(a*s for a,s,p in coeffs)==derivative)
        test("right-edge weights sum",sum(p for a,s,p in coeffs)==1)


def entropy_checks():
    # A finite rotation on 6 points, q=2, three labels. Check the law
    # of smooth names and the Shannon upper bound without rounding logs.
    # Entropy here is encoded by the integer product over atom counts.
    states = (0,0,1,2,2,1)
    weights = ((2,0,0),(1,1,0),(0,2,0),(0,0,2),(1,0,1),(0,2,0))
    for r in (1,2,3,4):
        joint = Counter()
        for j in range(6):
            ids = [(j+2*i)%6 for i in range(r)]
            z = tuple(states[t] for t in ids)
            for y in product(range(3),repeat=r):
                weight = 1
                for t,b in zip(ids,y):
                    weight *= weights[t][b]
                if weight:
                    joint[y,z] += weight
        N = 6*(2**r)
        test("name probabilities",sum(joint.values())==N)
        def marginal(fn):
            d = Counter()
            for (y,z),v in joint.items():
                d[fn(y,z)] += v
            return d
        def e(d):
            # exp(N*H) for integer counts summing to N
            denominator = 1
            for a in d.values():
                denominator *= a**a
            return F(N**N,denominator)
        ez = e(marginal(lambda y,z:z))
        ey = e(marginal(lambda y,z:y))
        rhs = ez
        for i in range(r):
            rhs *= e(marginal(lambda y,z:(y[i],z[i]))) / e(marginal(lambda y,z:z[i]))
        test("conditional entropy comparison", ey <= e(joint) <= rhs)



def dominated_checks():
    # Orthogonal model in (u, stable, central q, central p) order.
    # The central rate varies from edge to edge; each edge is dominated.
    edges = []
    scales = [F(1)]
    for b in (3, 8, 15, 24):
        u = 64*(1+b)
        m = diag(mat([u,0],[0,F(1,u)]),mat([b,0],[0,F(1,b)]))
        edges.append(m)
        scales.append(scales[-1]*8*(1+b))  # sqrt((1+b)u)
        test("segment domination", F(1+b,u)==F(1,64))
        for step in (m,inv(m)):
            # Project onto slow and contracting rows, in either orientation.
            rows = step[1:] if step is m else step[:1]+step[2:]
            ell = plus(eye(3),mul(rows,tr(rows)))
            test("ellipsoid determinant", det(ell) <= 8*b*b)
            test("ellipsoid and amplitude", det(ell)**2*vol4(step) <= 1024*F(b*b,u*u))
    for seq, weights in ((edges,scales),([inv(x) for x in reversed(edges)],
                                         [scales[-1]/x for x in reversed(scales)])):
        for j,step in enumerate(seq):
            t = weights[j+1]/weights[j]
            strong = max(step[0][0],step[1][1])
            weak = max(step[2][2],step[3][3])
            test("variable edge weights", t/strong == F(1,8) and weak/t < F(1,8))
    # The absolute ratio for four cancelling runs, adjoining an identity plane.
    for length in (1,2,5,13):
        b = 2**length
        d = diag(mat([b,0],[0,F(1,b)]),Id)
        test("four cancelling runs", ratio4([d,inv(d)]*2) == (2*(b+F(1,b)))**4)


def mixture_checks():
    # The second coordinate below is the momentum in the base.
    orbit = (column(F(1,2),0), column(0,F(1,2)), column(F(1,2),F(1,2)))
    for i,x in enumerate(orbit):
        diff = minus(mul(A,x),orbit[(i+1)%3])
        test("three-cycle modulo the lattice", all(v[0].denominator==1 for v in diff))
    for s in (F(1,1000),F(1,8),F(6,25)):
        h = 2*eps*s
        m = mul(A,mat([1,0],[h,1]))
        fast = power(m,3)
        slow = mul(A,A,m)
        tf = fast[0][0]+fast[1][1]
        ts = slow[0][0]+slow[1][1]
        test("three-step derivative traces", tf==18+24*h+9*h*h+h**3 and
             ts==18+8*h and tf>ts>2)
    # lambda > 5/2; substitute that lower bound in both geometric series.
    estimate = (F(4,3)+F(2,5))/(1-F(4,3)*F(2,5))
    test("weighted Green contraction", estimate==F(26,7)<4 and estimate*F(3,200)<1)


    # A sampled C^1 window g(x)=x(1-x), with the two zero end values.
    for length in (2, 4, 10, 18, 32):
        size = length + 1
        vals = [i*(size-i) for i in range(size+1)]
        norm2 = sum(x*x for x in vals)
        energy = sum((b-a)**2 for a,b in zip(vals, vals[1:]))
        test("sampled Dirichlet quotient", F(energy, norm2) == F(10, size*size+1))
    for prob in (F(1,8), F(1,3), F(1,2), F(7,8)):
        fast, slow = F(5,3), F(4,3)
        avg = prob*fast + (1-prob)*slow
        test("weighted positive part", prob*max(fast-avg,0) + (1-prob)*max(slow-avg,0)
             == prob*(1-prob)*(fast-slow))
    # Range length below four, at most six nearby integers per pair,
    # each excluding parameter length at most 4/n^4 for a long lag.
    for n in (50, 64, 120):
        test("long-lag excluded length", F(n*(2*n-1)*6*4, n**4) < F(1,n))


def window_checks():
    x,y = 0,1
    for j in range(1,37):
        x,y = y,3*y-x
        if j % 3:
            continue
        period = power(A,2*j)
        test("period congruence", x>0 and x%4==0 and
             all(v%x==0 for row in minus(period,Id) for v in row))
        test("short period recurrence", minus(power(A,j),power(A,-j)) ==
             times(x,minus(A,inv(A))))
        for r in (0,1,2,5):
            # Complete visits to a j-slot interval in a 2j-periodic cycle.
            n = (2*r+1)*j
            count = sum(i%(2*j)<j for i in range(n))
            test("window equality fractions", count==(r+1)*j and
                 1-F(count,n)==(1-F(j,n))/2)
    for length in (1,2,5,8):
        values = [F((-1)**i*(i+2),length+1) for i in range(length)]
        # Endpoint differences of the zero-extended coefficient sequence.
        extended = [F(0)]+values+[F(0)]
        norm = sum(x*x for x in values)
        energy = sum((x-y)**2 for x,y in zip(extended,extended[1:]))
        test("path energy", energy==2*norm-2*sum(x*y for x,y in zip(values,values[1:])))
        for cut in range(length):
            left = sum((x-y)**2 for x,y in zip(values[:cut],values[1:cut+1]))
            right = sum((x-y)**2 for x,y in zip(values[cut:],values[cut+1:]))
            test("split path energy", (values[0]-values[cut])**2 +
                 (values[-1]-values[cut])**2 <= (length-1)*(left+right))


def shear_checks():
    # Identity frames, equal times on both sides, equal displacement.
    for j in (0,1,2,9,50):
        left = graph(power(D0,j))
        right = conj(graph(power(D0,-j)))
        cov = inv(times(-I,minus(left,right)))[1][1]
        test("midpoint covariance", cov==Z(F(1,2),F(j,2)))
        c = F(1,3)
        for a in (1,2,3):
            n = 3*a
            m = column(c)
            z = mat([cov])
            # Compare the general Wick recursion with unordered pair counts.
            # Use the recurrence for the number of ways of adding a pair.
            val, count = Z(0),1
            factor = Z(1)
            for k in range(n//2+1):
                val += count*c**(n-2*k)*factor
                count = count*(n-2*k)*(n-2*k-1)//(2*(k+1))
                factor *= cov
            test("higher shear moments", moment(m,z,(0,)*n)==val)


def main():
    gaussian_checks()
    absolute_checks()
    cubic_checks()
    geometry_checks()
    coupled_checks()
    mixed_checks()
    multirate_checks()
    strip_checks()
    entropy_checks()
    dominated_checks()
    mixture_checks()
    window_checks()
    shear_checks()
    for name,n in checks.items():
        print(f"  {n:4d}  {name}")
    print(f"PASS: {sum(checks.values())} exact checks in {len(checks)} groups.")
    print("Finite tests only. Analytic estimates and the entropy limit require the proof.")


if __name__ == "__main__":
    main()

