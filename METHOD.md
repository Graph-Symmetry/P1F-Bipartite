# Method, and why the list with |Aut| > 2 is complete

A 1-factorisation of K(n,n) is perfect if the union of any two of its factors is one cycle of length 2n. Here n = 13
(some steps are for any odd prime n). "Keeps the sides" means that an automorphism maps each side of K(n,n) to itself.

## Lemmas

**1. An automorphism g of prime order p that keeps the sides and fixes two factors has p = n.** The two factors form one
cycle through all vertices. g maps this cycle to itself, keeps both factors and both sides, so it is a rotation by an
even number of steps, and its order divides n.

**2. For n = 13 the orders 5, 7 and 11 are impossible.** g permutes the 13 factors in cycles of length p, so the number
of fixed factors is 3, 6 or 2 modulo p. That is at least two, which contradicts Lemma 1.

**3. For p = 2 and p = 3 exactly one factor and exactly one vertex on each side are fixed.** 13 = 1 modulo p, so at least
one factor is fixed, and by Lemma 1 not two. Name the vertices so that the fixed factor joins left x to right x; then g
acts in the same way on both sides. If g fixed two left vertices x and x', it would fix the edge from left x to right x',
hence the factor with this edge, which is a second fixed factor. So at most one vertex per side is fixed, and since
13 = 1 modulo p, exactly one.

**4. A group of order 4 that keeps the sides fixes one factor and one vertex on each side, and moves the other 12
vertices of a side in 3 regular orbits.** By Lemma 3 each involution has one fixed factor and one fixed vertex per side.
Elements that commute keep each other's fixed points, so they are the same for the whole group.

## The cases

The names `subset1` to `subset5` are the folders in `runs/K13-13/result`.

Let G be the automorphism group, |G| > 2. Elements of odd order keep the sides.

1. **3 divides |G|:** `subset1`.
2. **13 divides |G|:** `subset5`. An element of order 13 moves the vertices of at least one side in one cycle. If it
   fixes the other side, the factorisation is the one of the cyclic Latin square of order 13. Otherwise both sides are
   moved in one cycle; the factors are all fixed (the cyclic square again) or moved in one cycle (a diagonally cyclic
   Latin square). The program makes all diagonally cyclic squares, and the cyclic square is one of them.
3. **Otherwise |G| is a power of 2, at least 4** (Lemma 2). Take a subgroup K of order 4.
   - K keeps the sides: `subset2` (cyclic) and `subset3` (four-group).
   - K does not: half of K keeps the sides, so K contains an involution t that keeps them and an element s that
     exchanges them, with st = ts and s² = 1 or t. This is `subset4`.

Every G with |G| > 2 is in one of these cases, so the five searches together give the complete list.

## The search

The normal form follows from Lemmas 3 and 4: the fixed factor is the identity, the fixed vertices are 0, and the group is
the same standard group on both sides. Row j is the factor that takes left vertex 0 to right vertex j, so an element g
takes row j to row g(j), and one entry of the square gives a whole orbit of entries. The search fills row 1 first, then
always the entry with the fewest possible values, and drops a partial square as soon as two rows close a cycle that is
too short.

The normal form is not unique. It can be changed by the permutations that commute with the group, by the automorphisms
of the group, and by exchanging the two sides. The search keeps a square only if row 1 is the smallest over all its rows
and all these changes. The smallest form of a square always passes this test, so no class is lost.

## The estimate for |Aut| = 2

This section is about all perfect 1-factorisations with |Aut| = 2. The atomic Latin squares are not estimated: those with a
symmetry, also of order 2, were all found by a complete search, see `atomic/README.md`.

The full search for all perfect 1-factorisations with a symmetry of order 2 is far too long for n = 13, so the number is estimated by sampling. One sample takes a random
branch through row 1 and some more levels, multiplies the numbers of possible values on the way (the weight), and then
searches everything below that point. The mean of weight × solutions is an unbiased estimate of the number L of all
normal forms. A class with |Aut| = 2 has 2^m m! normal forms, m = (n - 1)/2.

The estimate counts only classes whose symmetry keeps the sides. Classes whose only symmetry exchanges the sides are not
counted; for K(11,11) there are 100 of them, against 2,531.
