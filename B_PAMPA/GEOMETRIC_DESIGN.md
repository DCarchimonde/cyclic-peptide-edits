# B115 · Can reference geometry improve a fixed quantitative decoder?

## Initial protocol

Use the B55 original full-pool layout, exposure budget, eligibility and fixed raw decoder. The selector sees only the two structural Gram matrices, backbone assignment, sizes and row indices of query and eligible reference menus. Inputs exclude responses and archived prediction scores. A new acquisition policy is supported on the original decoder only if all four paired differences pass the B55-family criterion. Report the mixed decoder separately.

Let R and C denote the original noisy reference kernel and the cross-kernel from each query contrast to those references. Let S and H denote the corresponding matrices in the direction-averaged ring-state representation. R and S include a ridge of 0.25. All quantities are within-parent option differences. Average all unordered query contrasts equally within each parent and give each parent equal weight.

For a set J, let A be the deployed decoder's coefficient matrix C[:, J] times the inverse of R[J, J]. The primary score uses the inner product of the query ring contrast and its linear projection by A in the reference ring space, divided by both vector norms. The noise floor of 0.25 applies to both norms. Tied zero projections score zero. Select one reference maximizing this mean at each step, removing its backbone from consideration at later steps. The frozen quantitative decoder still uses only R and C.

Report five additional settings from this first phase. One removes the query norm, one removes both norms, one replaces the auxiliary state space by the equal-weight mixture, one adds the natural log of the conditional regularized pivot to the primary score and one adds that log pivot to the unnormalized cross-product. Conditional volume and alignment then have equal coefficients. All five secondary results remain exploratory. The development data informed the representation through B99–B112.

## Projection result and next experiment

The projection primary failed all four comparisons. The exploratory volume plus unnormalized inner product passed both Townsend contrasts but neither Kelly contrast. The normalization amplified weak query transfers, particularly for a single reference where the magnitude of a deployed coefficient cancels from the projected score. An interrupted benchmark replay had lacked one historic curve. A pivot guard also replaced divisions by zero for already excluded rows. The resulting schedule digests matched the first attempt exactly.

### Spectral experiment, planned after projection

Write B = (Cᵀ W H + Hᵀ W C) / 2 with the same per-query weights W as above. On selected columns J, the earlier volume plus inner product is exactly

    F(J) = log det R[J, J] + tr( inv(R[J, J]) B[J, J] ).

The second term is the derivative of the first under a perturbation by B. For a candidate coefficient vector v, vᵀ B v measures transfer shared by the two feature spaces. Negative eigenvalues identify disagreement. Retain only its positive modes to form B₊. The primary exploratory score replaces B by B₊ in F. Greedy acquisition is followed by one forward exchange pass optimizing the average over all eight prefixes, as in the exchange control. Test truncation to the first positive mode, the original signed B, and a finite perturbation log det(R + B₊) as alternatives. Record both greedy and exchange versions for all. The signed greedy version must reproduce the earlier volume plus inner product. The experiment reuses both development studies.

### Spectral result and residual experiment

Both signed-greedy schedule digests exactly reproduced volume plus inner product. The eight spectral variants all passed both Townsend contrasts and failed both Kelly contrasts. With the positive-mode exchange design, regret changed by −0.01266 and −0.01589 in Townsend, and by −0.00454 and +0.00168 in Kelly.

The leading principal direction of the original binary contrast matrix had weak overlap in both studies with leading modes of the state matrix. A direction of high variance could be a nuisance if the state representation cannot reproduce it. For an exploratory follow-up use X = √W C, Y = √W H and N = X − Y Y⁺ X. N contains original-query variation outside the state span. Replace B by B − NᵀN, retaining the volume term and one forward exchange sweep. The primary stress is that unshared variation can be as costly as transferred variation is beneficial. Alternatives use only −NᵀN, a penalty on all X (2B − XᵀX, corresponding to reduction in squared error), or a rank-one penalty on the top mode of X. Finally remove the largest eigencomponent of the unregularized original candidate Gram directly before computing volume, with and without B. These two controls also test whether simply removing dominant variation helps. All fits use only structural inputs.

### Residual result and anchor experiment

The penalty on the component outside the state span yielded lower mean regrets in all four comparisons. Only Townsend passed the uncertainty rule. At the first budget Kelly regret increased from 0.2104 to 0.2207 and at the last budget it decreased from 0.1998 to 0.1855 versus exchange. This pattern motivates preserving the first independent measurement before using the residual score to choose complements.

For the next exploratory stage, first maximize original unconditional contrast variance. Resolve mathematical ties within 1e−12 by the largest singleton residual transfer under the preceding method. Preserve that pair during selection and exchange of the next seven. Controls preserve the actual first greedy or first exchange measurement, or the first two exchange measurements. A separate alternative uses marginal volume plus the derivative of log correlation determinant. It subtracts the sum of the singleton transfer terms from the residual score so the transfer criterion applies only to interactions. Test this interaction variant with and without preserving the first maximum-variance pair. Keep the same benchmark.

### Anchor result and shrinkage experiment

The variance-first policy again passed only Townsend. Preserving the first exchange measurement passed three of four comparisons. The Kelly change relative to exchange was −0.0027 with upper protocol limit +0.0081. That first measurement now serves as an initial condition to assess whether exact projection gives weak directions too much influence.

Let G = YYᵀ divided by the number of eligible columns. Before selecting the remaining seven pairs, compute a regularized residual operator P = λ (G+λI)⁻¹ with λ = 0.25/8, reflecting the eight-pair budget. Replace NᵀN in the outside penalty by Xᵀ P X. This is the minimum fitting error plus ridge penalty for explaining each weighted original contrast as a combination of weighted ring contrasts. Controls omit the ridge contribution to this minimum (use Xᵀ P² X), use the one-pair noise scale 0.25, or use the average-noise scale across all eligible pairs 0.25 / pool size. Also report the full score without the first exchange anchor and a version subtracting singleton terms after the first measurement. All comparisons are exploratory.

### Shrinkage result and exchange experiment

The shrinkage score passed two contrasts, with the all-pairs sensitivity reaching three. The previous exchange-first result against Kelly greedy had an upper limit of −0.000000374, near zero. Conditioning on an initial measurement can stabilize some budgets while worsening others.

Test an exchange starting from the existing D-opt exchange order. For each position, consider all feasible replacements and retain only those that preserve or improve the outside-penalty score at *every* affected budget, up to 1e−10. Among survivors choose the replacement with the largest sum of increases. Each successful replacement must improve the sum by more than 1e−10. This preserves all initial geometric scores along the budget path. Test one forward pass. Controls reverse the pass, omit the individual-budget constraint, maximize the smallest increase, lock the first purchase, or start at the greedy baseline. The guarantee concerns the geometric objective. Regret is measured as before.
