from sage.all import ZZ, prod, cached_function, EllipticCurve
import hashlib
import random
import string

def GenhashMESSAGE(length):
    def random_string(length):
        characters = string.ascii_letters + string.digits  
        return ''.join(random.choices(characters, k=length))
    
    message = random_string(length)
    message_bytes = message.encode('utf-8')
    hash_object = hashlib.sha256(message_bytes)
    hash_hex = hash_object.hexdigest()
    hash_bin = bin(int(hash_hex, 16))[2:] 
    hash_bin = hash_bin.zfill(256)
    MESSAGE = [int(bit) for bit in hash_bin]
    
    return MESSAGE

'''
All the functions come from 
https://github.com/ThetaIsogenies/two-isogenies
https://github.com/GiacomoPope/ThetaCGL/tree/main
'''

def montgomery_coefficient(E):
    a_inv = E.a_invariants()
    A = a_inv[1]
    if a_inv != (0, A, 0, 1, 0):
        raise ValueError("The elliptic curve E is not in the Montgomery model.")
    return A

def _random_supersingular_curve(F):
    E = EllipticCurve(F, [1,0])
    K = E.random_point()
    E_rand = E.isogeny(K, algorithm="factored").codomain()

    return E_rand.montgomery_model()

# ============================================ #
#     Fast square root and quadratic roots     #
# ============================================ #

def canonical_root(a):
    """
    Very stupid and slow way, but it
    makes the sqrt match rust for all
    cases
    """
    a0, a1 = a.list()
    if a0.is_zero() and (int(a1) % 2) == 1:
        return -a
    if (int(a0) % 2) == 1:
        return -a
    return a


def invert_or_zero(x):
    if x == 0:
        return 0
    return 1 / x


def sqrt_Fp(x):
    p = x.parent().characteristic()
    exp = (p + 1) // 4

    r = x**exp
    if r * r != x:
        return 0
    if int(r) % 2 != 0:
        return -r
    return r


def sqrt_Fp2(x):
    assert x.is_square(), "Trying to take a square-root of a non-square..."
    F = x.parent()
    x0, x1 = x.list()

    if x1 == 0:
        lx0 = x0.is_square()
        if lx0:
            y0 = sqrt_Fp(x0)
            return F([y0, 0])
        else:
            y1 = sqrt_Fp(-x0)
            return F([0, y1])

    delta = x0**2 + x1**2
    sqrt_delta = sqrt_Fp(delta)

    y02 = (x0 + sqrt_delta) / 2
    if not y02.is_square():
        y02 -= sqrt_delta

    y0 = sqrt_Fp(y02)
    y1 = x1 / (y0 + y0)

    return F([y0, y1])


def fourth_Fp(x):
    p = x.parent().characteristic()
    exp = (p + 1) // 8

    r = x**exp
    if r * r * r * r != x:
        return 0

    if int(r) % 2 != 0:
        return -r
    return r


def fourth_Fp2(x):
    F = x.parent()
    x0, x1 = x.list()

    delta = x0**2 + x1**2
    n = fourth_Fp(delta)
    assert n * n * n * n == delta, "Fourth root didnt work"

    disc = (n**2 + x0) / 2
    disc_sqrt = sqrt_Fp(disc)
    assert disc_sqrt * disc_sqrt == disc, "disc_sqrt didnt work"

    # We do not know which of n or -n
    # is correct, test with legendre
    y02 = (n + disc_sqrt) / 2

    if not y02.is_square():
        y02 -= n
        n = -n

    if y02 == 0:
        y0 = sqrt_Fp(n)
        assert y0 * y0 == n, "n sqrt didnt work"
    else:
        y0 = sqrt_Fp(y02)
        assert y0 * y0 == y02, "y0^2 sqrt didnt work"

    y1 = x1 * invert_or_zero(4 * y0 * disc_sqrt)

    # Handle case with x1 = 0
    if x1 == 0 and disc == 0:
        y1 = y0

    r = F([y0, y1])
    assert r**4 == x, "Whole thing is broken??"
    return r

def eighth_Fp(x):
    p = x.parent().characteristic()
    exp = (p + 1) // 16

    r = x**exp
    if r**8 != x:
        raise ValueError("eighth root failed in Fp")

    if int(r) % 2 != 0:
        return -r
    return r


def eighth_Fp2(x):
    """
    Compute 8th roots in Fp2
    """
    def inner_sqrt(A0, N1, check_square=False):
        """
        Follows TODO but with a modification to avoid
        multiple inversions
        """
        # Compute the disc
        C1 = (A0 + N1) / 2

        # For the last sqrt we need to ensure C1 is a square
        if check_square and not C1.is_square():
            C1 = (A0 - N1) / 2
            N1 = -N1
        assert C1.is_square(), "C1 must be a square..."
        
        # When C1 is zero only when x1 is zero
        C1_is_zero = C1.is_zero()
        if C1.is_zero():
            assert x1 == 0
            A1 = sqrt_Fp(N1)
            assert A1 * A1 == N1, "N1 sqrt failed..."
        else:
            A1 = sqrt_Fp(C1)
            assert A1 * A1 == C1, "A1 sqrt failed..."

        return A1, C1_is_zero

    F = x.parent()
    x0, x1 = x.list()
    delta = x0**2 + x1**2
    n = eighth_Fp(delta)
    assert n**8 == delta, "Eighth root didnt work"

    # Compute the first sqrt, whether or not the disc is zero
    # leaves us with an edge case (corresponds to x1 = 0)
    A1, C1_is_zero = inner_sqrt(x0, n**4)
    
    # Handle the edge case
    if C1_is_zero:
        B0 = 2*A1**2
        A1_prime = 0
    else:
        B0 = x1
        A1_prime = A1

    # Compute the remaining square roots
    A2, _ = inner_sqrt(A1_prime, n**2)
    A3, _ = inner_sqrt(A2, n**1, check_square=True)

    # Do one inversion and computation for the imaginary part
    den = invert_or_zero(8*A1*A2*A3)
    B3 = B0 * den

    return F([A3, B3])

def print_info(str, banner="="):
    """
    Print information with a banner to help
    with visibility during debug printing
    """
    print(banner * 80)
    print(f"{str}".center(80))
    print(banner * 80)


import cypari2

# ===================================== #
#  Fast DLP solving using Weil pairing  #
# ===================================== #

# Make instance of Pari
pari = cypari2.Pari()

def discrete_log_pari(a, base, order):
    """
    Wrapper around pari discrete log. Works like a.log(b),
    but allows us to use the optional argument order. This
    is important as we skip Pari attempting to factor the
    full order of Fp^k, which is slow.
    """
    x = pari.fflog(a, base, order)
    return ZZ(x)


def weil_pairing_pari(P, Q, D, check=False):
    """
    Wrapper around Pari's implementation of the Weil pairing
    Allows the check of whether P,Q are in E[D] to be optional
    """
    if check:
        nP, nQ = D * P, D * Q
        if nP.is_zero() or nQ.is_zero():
            raise ValueError("points must both be n-torsion")

    return pari.ellweilpairing(P.curve(), P, Q, D)




def batch_cofactor_mul_generic(G_list, pis, group_action, lower, upper):
    """
    Input:  A list of elements `G_list`, such that
                G is the first entry and the rest is empty
                in the sublist G_list[lower:upper]
            A list `pis` of primes p such that
                their product is D
            The `group_action` of the group
            Indices lower and upper
    Output: None

    NOTE: G_list is created in place
    """

    # check that indices are valid
    if lower > upper:
        raise ValueError(f"Wrong input to cofactor_multiples()")

    # last recursion step does not need any further splitting
    if upper - lower == 1:
        return

    # Split list in two parts,
    # multiply to get new start points for the two sublists,
    # and call the function recursively for both sublists.
    mid = lower + (upper - lower + 1) // 2
    cl, cu = 1, 1
    for i in range(lower, mid):
        cu = cu * pis[i]
    for i in range(mid, upper):
        cl = cl * pis[i]
    # cl = prod(pis[lower:mid])
    # cu = prod(pis[mid:upper])

    G_list[mid] = group_action(G_list[lower], cu)
    G_list[lower] = group_action(G_list[lower], cl)

    batch_cofactor_mul_generic(G_list, pis, group_action, lower, mid)
    batch_cofactor_mul_generic(G_list, pis, group_action, mid, upper)


@cached_function
def has_order_constants(D):
    """
    Helper function, finds constants to
    help with has_order_D
    """
    D = ZZ(D)
    pis = [p for p, _ in D.factor()]
    D_radical = prod(pis)
    Dtop = D // D_radical
    return Dtop, pis


def has_order_D(G, D, multiplicative=False):
    """
    Given an element G in a group, checks if the
    element has order exactly D. This is much faster
    than determining its order, and is enough for 
    many checks we need when computing the torsion
    basis.

    We allow both additive and multiplicative groups
    which means we can use this when computing the order
    of points and elements in Fp^k when checking the 
    multiplicative order of the Weil pairing output
    """
    # For the case when we work with elements of Fp^k
    if multiplicative:
        group_action = lambda a, k: a**k
        is_identity = lambda a: a == 1
        identity = 1
    # For the case when we work with elements of E / Fp^k
    else:
        group_action = lambda a, k: k * a
        is_identity = lambda a: a.is_zero()
        identity = G.curve()(0)

    if is_identity(G):
        return False

    D_top, pis = has_order_constants(D)

    # If G is the identity after clearing the top
    # factors, we can abort early
    Gtop = group_action(G, D_top)
    if is_identity(Gtop):
        return False

    G_list = [identity for _ in range(len(pis))]
    G_list[0] = Gtop

    # Lastly we have to determine whether removing any prime 
    # factors of the order gives the identity of the group
    if len(pis) > 1:
        batch_cofactor_mul_generic(G_list, pis, group_action, 0, len(pis))
        if not all([not is_identity(G) for G in G_list]):
            return False

    return True

def random_point(E):
    """
    Returns a random point on the elliptic curve E
    assumed to be in Montgomery form with a base
    field which characteristic p = 3 mod 4
    """
    A = E.a_invariants()[1]
    if E.a_invariants() != (0, A, 0, 1, 0):
        raise ValueError(
            "Function `generate_point` assumes the curve E is in the Montgomery model"
        )

    # Try 1000 times then give up, just protection
    # for infinite loops
    F = E.base_ring()
    for _ in range(1000):
        x = F.random_element()
        y2 = x * (x**2 + A * x + 1)
        if y2.is_square():
            y = sqrt_Fp2(y2)
            return E(x, y)

    raise ValueError(
        "Generated 1000 points, something is probably going wrong somewhere."
    )


def generate_point(E, x_start=0):
    """
    Generate points on a curve E with x-coordinate
    i + x for x in Fp and i is the generator of Fp^2
    such that i^2 = -1.
    """
    F = E.base_ring()
    one = F.one()

    if x_start:
        x = x_start + one
    else:
        x = F.gen() + one

    A = E.a_invariants()[1]
    if E.a_invariants() != (0, A, 0, 1, 0):
        raise ValueError(
            "Function `generate_point` assumes the curve E is in the Montgomery model"
        )

    # Try 1000 times then give up, just protection
    # for infinite loops
    for _ in range(1000):
        y2 = x * (x**2 + A * x + 1)
        if y2.is_square():
            y = sqrt_Fp2(y2)
            yield E(x, y)
        x += one

    raise ValueError(
        "Generated 1000 points, something is probably going wrong somewhere."
    )


def generate_point_order_D(E, D, x_start=0):
    """
    Input:  An elliptic curve E / Fp2
            An integer D dividing (p +1)
    Output: A point P of order D.
    """
    p = E.base().characteristic()
    n = (p + 1) // D

    Ps = generate_point(E, x_start=x_start)
    for G in Ps:
        P = n * G

        # Case when we randomly picked
        # a point in the n-torsion
        if P.is_zero():
            continue

        # Check that P has order exactly D
        if has_order_D(P, D):
            P._order = ZZ(D)
            yield P

    raise ValueError(f"Never found a point P of order D.")

def compute_point_order_D(E, D, x_start=0):
    """
    Wrapper function around a generator which returns the first
    point of order D
    """
    return generate_point_order_D(E, D, x_start=x_start).__next__()

def compute_linearly_independent_point_with_pairing(E, P, D, x_start=0):
    """
    Input:  An elliptic curve E / Fp2
            A point P ∈ E[D]
            An integer D dividing (p +1)
    Output: A point Q such that E[D] = <P, Q>
            The Weil pairing e(P,Q)
    """
    Qs = generate_point_order_D(E, D, x_start=x_start)
    for Q in Qs:
        # Make sure the point is linearly independent
        pair = weil_pairing_pari(P, Q, D)
        if has_order_D(pair, D, multiplicative=True):
            Q._order = ZZ(D)
            return Q, pair
    raise ValueError("Never found a point Q linearly independent to P")

def batched_inversion(*input):
    """
    Given k values, compute the inverse using
    3(k-1) multiplications and one inversion
    """
    # for values a0, a1, ..., an compute
    # a0, a0a1, a0a1a2, ... a0...an using
    # (k-1) multiplications
    multiples = [input[0]]
    for ai in input[1:]:
        multiples.append(ai * multiples[-1])

    # Compute 1 / (a0a1a2...an)
    last_multiple = multiples[-1]
    inverses_multiples = [1 / last_multiple]

    # Compute (a0a1a2...an)^-1, (a0a1a2...a(n-1)) ... a0^-1
    # using k-1 multiplications
    for ai in reversed(input[1:]):
        inverses_multiples.append(ai * inverses_multiples[-1])

    # Reverse for easy ordering below
    # inverses_multiples = a0^-1, (a0a1)^-1 ...(a0a1...an)^-1
    inverses_multiples = inverses_multiples[::-1]
    inverses = [inverses_multiples[0]]

    # Compute the inverse of each element from multiples and
    # their inverses using k-1 multiplications
    k = len(input)
    for i in range(1, k):
        inverses.append(inverses_multiples[i] * multiples[i - 1])

    return inverses
