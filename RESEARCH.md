# Erdős Problem 1033: the largest value of h(n) - y0·n for n >= 100

**Label: partial result. It narrows an open question about the finite error term to two explicit orders. It does not change the asymptotics of h(n), which are due to others.**

## Setting
For a graph G let M(G) be the largest degree sum d(x)+d(y)+d(z) over triangles xyz. h(n) is the minimum of M(G) over graphs with n vertices and more than n²/4 edges. Let y0 = 1.463877226961... be the smallest real root of
P(y) = 384y⁷ + 1744y⁶ - 832y⁵ - 86712y⁴ + 379016y³ - 697963y² + 617212y - 215708.

Used as input (not ours):
- **Lower bound** (Stephen White, "The Butterfly Constant for Triangle Degree Sums", github.com/stephenwhite-research/math, December 2026, verified in Lean): M(G) >= 4·e(G)·y0/n > y0·n whenever e(G) > n²/4.
- The butterfly construction (posted on the Erdős problems forum, optimised by Wouter Cames van Batenburg, July 2026) and White's version of it with integer parameters. White proves y0·n < h(n) < y0·n + 5/4 for n >= 100 and asks (open question 1) for the exact value of max over n >= 100 of h(n) - y0·n. White notes that h(112) = 165, so the maximum lies in [165 - 112·y0, 5/4), where 165 - 112·y0 = 1.045750...

## Result
**Theorem.** For every n >= 100 other than 140 and 168, h(n) - y0·n <= 165 - 112·y0, with equality only at n = 112. Moreover h(140) is 205 or 206 and h(168) is 246 or 247. Hence the maximum over n >= 100 is one of three numbers:

| case | maximum | attained at |
|---|---|---|
| h(168) = 247 | 247 - 168·y0 = 1.068625... | n = 168 |
| h(168) = 246, h(140) = 206 | 206 - 140·y0 = 1.057188... | n = 140 |
| h(168) = 246, h(140) = 205 | 165 - 112·y0 = 1.045750... | n = 112 |

**Not settled:** which case holds. h(168) = 246 means that there is a graph with 168 vertices, 7057 edges and M <= 246; White's bound allows at most 7057 edges. h(140) = 205 needs 4901 edges with M <= 205, and the bound allows at most 4901. The construction below reaches 7056 and 4900, one edge short in both cases (all parameters searched). A short simulated annealing run from those graphs (not included here) found nothing. We have no proof that such graphs do not exist.

## Proof
Put d = 165 - 112·y0 and T = floor(y0·n + d). It is enough to construct, for each n other than 140 and 168, a graph with n vertices, more than n²/4 edges and M <= T. Equality h(n) - y0·n = d for another n is impossible, since y0 is irrational.

For the two exceptional orders, the construction below with (a,b,c,S) = (60,35,10,11) and T = 206 gives 4905 edges for n = 140, and with (72,42,12,13) and T = 247 gives 7059 edges for n = 168. With White's lower bound this gives h(140) in {205, 206} and h(168) in {246, 247}.

**Construction.** Take integers a >= 1 and b, c, S >= 0, with w = n-a-b-c, u = T-n-a+c-S, v = a-b-c+S, 0 <= u <= c, 0 <= v <= a, 6a+3S <= 2T, S <= w, floor(S/2) < w-1. The vertex set is A ∪ B ∪ C ∪ W with sizes a, b, c, w. Join A completely to B and to W, and B completely to C. Between A and C put min(au,cv) edges with degrees at most u on the A side and at most v on the C side (cyclic filling). Inside W put a graph H in which the degrees of any two adjacent vertices sum to at most S. There are no other edges. The triangles are of type
- ABC: at most (b+w+u) + (a+c) + (b+v) = T;
- AWW: at most (b+w+u) + 2a + S = T;
- WWW: at most 3a + 3S/2 <= T.

**The graph H.** Let s = floor(S/2). If S is even, take a graph with all degrees s, except one degree s-1 if ws is odd: floor(ws/2) edges. If S = 2s+1, let h = floor(ws/(2s+1)). Choose h vertices of degree s+1, pairwise nonadjacent, with all their neighbours among the other l = w-h vertices, spread cyclically. Since S <= w we have l >= w(s+1)/(2s+1) >= s+1, so this is possible, and since h(s+1) <= ls, each of the l vertices receives at most s of these edges. Fill the l vertices up to degree s among themselves (the missing degrees take at most two consecutive values), up to one unit of parity. This gives floor((ws+h)/2) edges. In both cases e(H) >= wS/4 - w/(4S) - 1.

**100 <= n <= 20000.** `check_small.py` finds parameters with at least floor(n²/4)+1 edges for every n except 140 and 168, in integer arithmetic. For larger n this rests on the edge formula above; `check_graphs.py` also builds the graphs explicitly for n = 100 to 260 and every third n from 261 to 400, and measures edges and M directly.

**n >= 20000.** Treat S as real and write E(S) for the edge count with wS/4 inside W. For fixed a, b, c, T it is largest at
S* = [a(T-n-a) + c(b+c)]/(a+c), where au = cv, with value E*. It drops by (a-w/4) per unit to the right of S* and by (c+w/4) per unit to the left. Also ∂E*/∂T = a(c+w/4)/(a+c).

With (A,B,C) = (a,b,c)/n and T = y0·n we have 4(A+C)(E*/n² - 1/4) = F(A,B,C), a cubic that vanishes with its gradient at the butterfly point z = (z1,z2,z3) (found by White; checked again here modulo P). Let (a,b,c) run over the 125 points (nearest integers to n·z) + {-2,...,2}³. Every coordinate is within 5/2 of n·z, so E* >= n²/4 - 15 at T = y0·n.

The shifts change S* mod 1 by i·gA + j·gB + k·gC up to an error of at most 0.0022, where g is the gradient of S* at z. The 125 residues leave no circular gap above 0.0185. Here S* is taken at the actual T, and its effect on the shifts is included in the 0.0022. Since 0.0185 + 2·0.0022 <= 0.017 + 0.006, for one of the points there is an integer S with -0.017 <= S - S* <= 0.006. This costs at most 0.0023·n edges.

On the other hand T - y0·n > d - 1 > 0.0457, which gains at least 0.0052·n edges. Altogether e(G) - n²/4 >= 0.0029·n - 17 > 1, where 17 covers the 15 above and the loss w/(4S) + 1 inside W. `check_large.py` verifies each of these constants with exact rational and interval arithmetic, and also the inequalities required of the parameters. ∎

## Reproduce (Python 3, standard library)
```
python check_small.py 100 20000     # prints [140, 168]
python check_large.py
python check_graphs.py 100 260 1
python check_graphs.py 261 400 3
```
Each takes seconds.

## Novelty
On 22 December 2026 we looked at White's paper and repository, the submissions on erdosproblemaday.com, GitHub repositories and issues, DataCite and a web search, and found no answer to this question. That is a search miss, not proof of novelty. We did not read erdosproblems.com.

## Who did what
The choice of question, proof, programs and text were produced by Claude (Anthropic, in Claude Code) working for backlands420. No human has checked the mathematics.
