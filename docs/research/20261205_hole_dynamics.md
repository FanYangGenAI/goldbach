# Exact hole dynamics

Let p_n denote the nth odd prime, U_n={p_i+p_j: i,j≤n}, E_n={6,8,...,2p_n} minus U_n. Let V_{n+1}={p_{n+1}+p_i:i≤n+1}, W_{n+1}={2p_n+2,2p_n+4,...,2p_{n+1}}. From U_{n+1}=U_n union V_{n+1}, and W disjoint from U_n, we obtain E_{n+1}=(E_n union W_{n+1}) minus V_{n+1}.

## Permanent-hole boundary
For a fixed even N≥6, all admissible odd prime summands are ≤N−3. Once p_{n+1}>N−3, no future new row can cover N, because the smallest new sum is p_{n+1}+3>N. Hence any N in E_n with N<p_{n+1}+3 is permanent. Conversely any permanent hole eventually falls below this boundary. Goldbach for N≥6 is equivalent to E_n intersect [6,p_{n+1}+1] being empty for every n (even integers only). The separate case 4=2+2 is immediate.

Example: p_n=7, U_n={6,8,10,12,14}; p_{n+1}=11 gives U_{n+1}={6,8,10,12,14,16,18,22}, leaving 20 as a temporary hole; adding 13 fills 20=7+13. This is an illustrative exact calculation, not a statistical experiment.

The recurrence does not ensure that holes are removed before their deadlines. The next target is to prove the invariant that no hole crosses the moving boundary p_{n+1}+3. Equivalently at each step, E_n intersect [6,p_{n+2}+1] must be contained in V_{n+1} (and the newly introduced W_{n+1} in that range must also be covered). This condition is not yet established and must not be assumed.

No background experiments. Main branch unchanged.
