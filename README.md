# Intervals in the poset of graphs

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07619](https://hexagonmath.org/2612.07619).

A graph is a set of points, some of which are connected by lines. If you delete points, together with their lines, you
get smaller graphs that are contained in the first one. In 2019 J. P. Smith studied all graphs with this order and left
several conjectures and questions [1]. The paper in this repository, [paper.tex](paper.tex), answers some of them.

## What lies between two graphs

Let H be a graph that is contained in a larger graph G. The interval [H,G] consists of all graphs that contain H and are
contained in G. Two graphs count as the same if they differ only by the position of their points. For example, between a
single point and a chain of three points there are four graphs:

    o        o--o        o  o        o--o--o

## Almost all intervals are as simple as possible

Take a large graph G and delete some of its points, so that H is left. In almost all cases the deleted points can be told
apart by their lines to H, and H fits into G at one place only. Then the graphs between H and G correspond to the choices
which of the deleted points are put back. If r points were deleted, there are exactly 2^r of them.

The paper proves that the share of these intervals among all intervals below graphs with n points tends to 1 as n grows.
Small graphs do not show this yet:

| points of G | intervals | share of the simple ones |
| --- | --- | --- |
| 4 | 62 | 62.9% |
| 5 | 318 | 52.2% |
| 6 | 2,458 | 45.8% |
| 7 | 29,774 | 42.1% |
| 8 | 671,477 | 41.4% |

In a sample of random graphs with 40 points and a random choice of the deleted points all 20 cases were of the simple
kind. The theorem answers Smith's question what share of the intervals have a Moebius function (see below) different from
0: almost all. It also confirms, in two precise senses, Smith's conjecture that almost all intervals are "shellable", a
property from topology.

## Two formulas

The Moebius function gives a whole number to every interval. An interval with only one graph gets 1. For all other
intervals [H,G] the numbers of [H,F], for all F between H and G, have the sum 0. In the example above the first three
graphs give 1, -1, -1, so the chain gives 1.

Smith looked at intervals that begin with n separate points and end with n chains, x of them with five points and y with
four. The conjecture was that the number is, up to the sign, an entry of this triangle, which is known from counting
certain paths:

    1
    1  1
    1  3  2
    1  6 10  5
    1 10 30 35 14

For example, two chains of five points give 2, and one chain of five and one of four points give -3. A second conjecture
was that n copies of the "house" (a square with a roof) give the Catalan numbers 1, 2, 5, 14, 42. Both are true. The paper
finds the numbers for n copies of every connected graph with five points. There are 21 of them:

| graph | numbers for n = 1, 2, 3, 4 |
| --- | --- |
| eight graphs, among them the chain and the house | 1, 2, 5, 14 |
| the "bull", a triangle with two horns | 2, 7, 30, 143 |
| the other twelve | 0, 0, 0, 0 |

## The smallest interval that goes up, down and up again

Sort the graphs of an interval by their number of points and count them. For the intervals that begin with a single point,
M. K. Goldberg conjectured in the 1960s that these counts first go up and then go down [7], and Smith conjectured the same
for all intervals. It was known that this is false: D. Stanton found an example for partitions of numbers in 1990 [2], and
V. Vatter noted in 2026 that it carries over to graphs, with 24 points [3]. The paper gives the smallest examples.

- Take two groups of four points, connect all points within each group, and add two lines between the groups that have no
  point in common. This graph contains 1, 2, 3, 6, 5, 6, 2, 1 graphs with 1 to 8 points.
- If only connected graphs count, seven points are enough. The cube without one corner contains 1, 1, 1, 3, 2, 3, 1
  connected graphs with 1 to 7 points. You can check this with a pencil.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes less than a minute. The last line has to be CONFIRMED.
The program makes smaller graphs by deleting points and computes the numbers from the definitions. It goes through all
intervals below graphs with at most 8 points.

    python3 second_check.py

This takes about half a minute, shares no code with the first program and uses other methods. Both programs run on GitHub
after every change.

The programs cover small cases only. That the statements hold in general rests on the proofs, with one exception: that
there are no smaller examples in the last section is the result of the computation.

## Earlier work

- Smith [1] introduced these questions and proved the case of n chains of five points, with another method.
- Stanton [2] and Vatter [3] are the source of the first example against the last conjecture.
- Goldberg's conjecture is reported by V. G. Vizing [7]. M. Pouzet and I. G. Rosenberg [4] asked the same question in 1986 for
  more general structures.
- That the counts go up at least until half of the points is due to M. Pouzet and I. G. Rosenberg [4]. V. B. Mnukhin and
  I. J. Siemons [5] state it for graphs.
- The first theorem needs the fact that in almost all graphs most parts look different from all other parts. This was proved
  by A. D. Korshunov [8] in 1971 and, independently, by P. Erdos and J. Komlos [9] in 1973. V. Mueller [6] proved in 1976
  that all large parts look different. The paper adds the step from parts of a graph to intervals. Korshunov also proved
  that Goldberg's conjecture is true for almost all graphs, apart from the part of it that [4] proves for all graphs.

How the work was made is stated in the Acknowledgments of the paper.

1. J. P. Smith, [The poset of graphs ordered by induced containment](https://arxiv.org/abs/1806.01821), *Journal of
   Combinatorial Theory, Series A* 168 (2019), 348-373.
2. D. Stanton, [Unimodality and Young's lattice](https://doi.org/10.1016/0097-3165(90)90004-G), *Journal of Combinatorial
   Theory, Series A* 54 (1990), 41-53.
3. V. Vatter, [An assortment of problems in permutation patterns: unimodality, equivalence, derangements, and
   sorting](https://arxiv.org/abs/2602.16355), *Discrete Mathematics & Theoretical Computer Science* 28:1 (2026).
4. M. Pouzet and I. G. Rosenberg, [Sperner properties for groups and
   relations](https://doi.org/10.1016/S0195-6698(86)80007-5), *European Journal of Combinatorics* 7 (1986), 349-370.
5. V. B. Mnukhin and I. J. Siemons, [On the Livingstone-Wagner theorem](https://doi.org/10.37236/1782), *Electronic
   Journal of Combinatorics* 11 (2004), R29.
6. V. Mueller, [Probabilistic reconstruction from subgraphs](https://dml.cz/handle/10338.dmlcz/105731), *Commentationes
   Mathematicae Universitatis Carolinae* 17 (1976), 709-719.
7. V. G. Vizing, [Some unsolved problems in graph theory](https://www.mathnet.ru/eng/rm5685), *Uspekhi Matematicheskikh Nauk*
   23 (1968), no. 6, 117-134, page 121 (Russian).
8. A. D. Korshunov, [Number of nonisomorphic subgraphs in an n-point graph](https://www.mathnet.ru/eng/mzm9666),
   *Matematicheskie Zametki* 9 (1971), 263-273 (Russian).
9. P. Erdos and J. Komlos, [On the capacity of graphs](https://doi.org/10.1007/BF02018467), *Periodica Mathematica
   Hungarica* 3 (1973), 125-133.

## License

The programs are under the MIT License (see [LICENSE](LICENSE)), the paper and the text under CC BY 4.0 (see
[LICENSE-TEXT.md](LICENSE-TEXT.md)).
