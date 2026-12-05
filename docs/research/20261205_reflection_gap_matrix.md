# Reflection and prime-gap matrix

Let p_i enumerate odd primes. Red lines y=x-√2 p_i and blue lines y=-x+√2 p_j intersect at P_ij=((p_i+p_j)/√2,(p_j-p_i)/√2). Reflection about x=√2 R maps red line i to y=-x+√2(2R-p_i). A reflected line coincides with an original blue line iff p_i+p_j=2R. This is an equivalent reformulation, not a proof.

## Gaps and rectangles
g_i=p_{i+1}-p_i is the perpendicular distance between consecutive red lines (vertical separation √2 g_i). D_{i,m}=p_{i+m}-p_i satisfies D_{i,m+1}=D_{i,m}+g_{i+m}, D_{i+1,m}-D_{i,m}=g_{i+m}-g_i.

P_{i+1,j}-P_{i,j}=g_i(1,-1)/√2 and P_{i,j+1}-P_{i,j}=g_j(1,1)/√2. These vectors are orthogonal; adjacent cells are rectangles. P_{i,j}+P_{i+1,j+1}=P_{i+1,j}+P_{i,j+1}.

The horizontal projection scaled by √2 is M_ij=p_i+p_j. M_{i+1,j+1}=M_{i+1,j}+M_{i,j+1}-M_ij. A cell has projections a,a+g_i,a+g_j,a+g_i+g_j. For gaps 2 and 4 these cover four consecutive even integers.

Define U_n={p_i+p_j:1≤i,j≤n}. Then U_{n+1}=U_n ∪ {p_{n+1}+p_i:1≤i≤n+1}. This is exact. Symmetry, monotonicity and rectangle identities do not by themselves imply coverage of every even integer. Next step: characterize permanent versus temporary holes and investigate how new rows fill them.

No background experiment or main-branch merge. All identities are algebraic; no numerical claim is made here.
