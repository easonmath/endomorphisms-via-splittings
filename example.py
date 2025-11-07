from FindEndomorphism import FindEndomorphism, FindSmallEndomorphism
from FindIsogeny import FindIsogeny, FindSmallIsogeny
from utilities import _random_supersingular_curve
from utilities import *
from sage.all import GF

a = 5
b = 3
p = 2**a*3**b - 1
F = GF(p)
Fp2 = GF(p**2, name="i", modulus=[1,0,1])
i = Fp2.gen()



############################ Finding Endomorphism Test #############################
print_info("FindEndomorphism TEST")
E_start = _random_supersingular_curve(Fp2)
# Zero Test
print(f"##################################### ZERO TEST #####################################")
print(f"\nWe now check the image of the identity point via the endomorphism:")
_, endo_id_image = FindEndomorphism(E_start, E_start(0))
print(endo_id_image)
# Order Test
print(f"##################################### Order TEST #####################################")
endo_tor_ord = 16
endo_tor = compute_point_order_D(E_start, endo_tor_ord, x_start=0)
print(f"\nWe check the image of a {endo_tor_ord}-torsion point {endo_tor}.")
_, endo_tor_image = FindEndomorphism(E_start, endo_tor)
print(f"It is {endo_tor_image} having order {endo_tor_image.order()}\n")



############################ Finding Small Endomorphism Test #############################
print_info("FindSmallEndo TEST")
# Zero Test
print(f"##################################### ZERO TEST #####################################")
print(f"\nWe now check the image of the identity point via the isogeny")
_, sm_endo_id_image = FindSmallEndomorphism(E_start, E_start(0), N=10, randomize=0)
print(f"It is {sm_endo_id_image}")
# Order Test
print(f"##################################### Order TEST #####################################")
sm_endo_tor_ord = 16
sm_endo_tor = compute_point_order_D(E_start, sm_endo_tor_ord, x_start=0)
print(f"\nWe check the image of a {sm_endo_tor_ord}-torsion point {sm_endo_tor}.")
_, sm_tor_image = FindSmallEndomorphism(E_start, sm_endo_tor, 10, 0)
print(f"It is {sm_tor_image} having order {sm_tor_image.order()}.\n")



############################# Finding Isogeny Test #############################
print_info("FindIsogeny TEST")
Ea = _random_supersingular_curve(Fp2)
Eb = _random_supersingular_curve(Fp2)
# Zero Test 
print(f"##################################### ZERO TEST #####################################")
print(f"\nWe now check the image of the identity point via the isogeny")
_, isog_id_image = FindIsogeny(Ea, Eb, Ea(0))
print(f"It is {isog_id_image}.\n")
# Order Test
isog_tor_ord = 16
isog_tor = compute_point_order_D(Ea, isog_tor_ord, x_start=0)
print(f"##################################### ORDER TEST #####################################")
print(f"\nWe check the image of a {isog_tor_ord}-torsion point {isog_tor}.")
_, isog_tor_image = FindIsogeny(Ea, Eb, isog_tor)
print(f"It is {isog_tor_image} having order {isog_tor_image.order()}.\n")



############################# Finding Small Isogeny Test #############################
print_info("FindSmallIsogeny TEST")
Ec = _random_supersingular_curve(Fp2)
Ed = _random_supersingular_curve(Fp2)
# Zero Test 
print(f"##################################### ZERO TEST #####################################")
print(f"\nWe now check the image of the identity point via the isogeny")
_, sm_isog_id_image = FindSmallIsogeny(Ec, Ed, Ec(0), 10, 0)
print(f"It is {sm_isog_id_image}.\n")
# Order Test 
sm_isog_tor_ord = 16
sm_isog_tor = compute_point_order_D(Ea, sm_isog_tor_ord, x_start=0)
print(f"##################################### ORDER TEST #####################################")
print(f"\nWe check the image of a {sm_isog_tor_ord}-torsion point {sm_isog_tor}.")
_, sm_isog_tor_image = FindSmallIsogeny(Ea, Eb, sm_isog_tor, 10, 0)
print(f"It is {sm_isog_tor_image} having order {sm_isog_tor_image.order()}.\n")