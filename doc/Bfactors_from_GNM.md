# B-factor esimation from GNM

*(notes)*

In GNM, B-factors can be modeled from the residue mean-square fluctuations (MSF). For the slow modes:

$$
B_i = \frac{8\pi^2}{3}\left\langle \Delta r_i^2 \right\rangle
$$

A conventional scalar GNM fluctuation prediction is:

$$
\left\langle \Delta r_i^2 \right\rangle
\frac{k_B T}{\gamma}
\sum_{k \in S}
\frac{[v_k]_i^2}{\lambda_k}$$

where:

- $v_k$ is normalized eigenvector $k$

- $ is its eigenvalue

- $\gamma$ is the spring constant

- $S$ is the selected set of nonzero modes

- $k_BT$ provides the physical scale
  Therefore:

$$
B_i =
\frac{8\pi^2 k_BT}{3\gamma}
\sum_{k \in S}
\frac{[v_k]_i^2}{\lambda_k}$$

Because $\gamma$ is not stored in GNM, this project can naturally calculate a shape using a unit $k_BT/\gamma$, then scale it experimentally.

## Calculation

```julia
function predicted_bfactors(
    model::GNM;
    modes=nothing,
    scale=nothing,
)
    eigenvalues, eigenvectors = compute_gnm_modes(model)

    tolerance = 10 * eps(Float64) * max(1.0, maximum(abs, eigenvalues))
    nonzero = findall(eigenvalues .> tolerance)

    selected = isnothing(modes) ? nonzero : nonzero[1:modes]

    raw = sum(
        eigenvectors[:, k] .^ 2 ./ eigenvalues[k]
        for k in selected
    )

    if isnothing(scale)
        scale = 8π^2 / 3
    end

    return 
```



The covariance function could also be used:

```julia
covariance = compute_covariance(model; m=20)
raw = diag(covariance)
predicted = (8π^2 / 3) .* raw
```



## Fitting to the experimental values

Usually the spring constant and thermodynamic scale are unknown. The predicted profile is therefore compared after linear fitting:

$$
B_i^\mathrm{experimental}  
\approx a + b,x_i  $$

where:

$$ 
x_i =  
\sum_k \frac{[v_k]_i^2}{\lambda_k}  $$

```julia
x = diag(compute_covariance(model; m=20))
experimental = [atom.beta for atom in calphas]

xmean = mean(x)
bmean = mean(experimental)

slope = sum((x .- xmean) .* (experimental .- bmean)) /
        sum((x .- xmean) .^ 2)

offset = bmean - slope * xmean
predicted = offset .+ slope .* x
```

The slope absorbs:

- Spring constant
- Temperature
- Choice of modes
- Coordinate/unit conventions
- Crystal-environment effects

`offset` absorbs static or nonspecific contributions.



## Mode count sensitivity

A useful experiment is to plot experimental versus predicted profiles for several values:

```julia
for m in (1, 5, 10, 20, length(nonzero))
    x = diag(compute_covariance(model; m=m))
    # Fit and compare x with experimental B-factors.
end
```

Compare correlation coefficients:

```julia
using Statistics

r = cor(experimental, x)
```

A high Pearson correlation indicates similar flexibility distribution even when the absolute scale is imperfect.

For crystallographic refinement, experimental B-factors contain translational, rotational, crystal-contact, disorder, and model-resolution effects. Consequently, the raw `8π²/3` conversion is physically motivated, but the fitted scaling is generally more useful for practical comparison.
