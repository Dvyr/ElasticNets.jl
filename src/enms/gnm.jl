"""
Gaussian Network Model (GNM) implementation for protein internal dynamics analysis.

Provides functions to compute the Kirchhoff matrix, eigenvalues, and eigenvectors for a given protein structure.
"""

"""
    GNM

A Gaussian Network Model containing a descriptive name, Kirchhoff matrix, and
node coordinates.

# Fields
- `name`: Descriptive name for the model.
- `kirchhoff`: Kirchhoff matrix.
- `coordinates`: Selected atom coordinates as an `n × 3` matrix.
"""
struct GNM{
    K<:AbstractMatrix{<:Real},
    C<:AbstractMatrix{<:Real},
}
    name::String
    kirchhoff::K
    coordinates::C

    function GNM(
        name::AbstractString,
        kirchhoff::K,
        coordinates::C,
    ) where {
        K<:AbstractMatrix{<:Real},
        C<:AbstractMatrix{<:Real},
    }
        size(kirchhoff, 1) == size(kirchhoff, 2) ||
            throw(ArgumentError("kirchhoff must be a square matrix"))
        issymmetric(kirchhoff) ||
            throw(ArgumentError("kirchhoff must be symmetric"))
        size(coordinates, 2) == 3 ||
            throw(ArgumentError("coordinates must have three columns"))
        size(kirchhoff, 1) == size(coordinates, 1) ||
            throw(ArgumentError(
                "kirchhoff and coordinates must have the same number of nodes"
            ))
        all(isfinite, kirchhoff) ||
            throw(ArgumentError("kirchhoff must contain only finite values"))
        all(isfinite, coordinates) ||
            throw(ArgumentError("coordinates must contain only finite values"))

        return new{K,C}(String(name), kirchhoff, coordinates)
    end
end

"""
    GNM(name, atoms; cutoff=7.0, gamma=1.0)

Construct a GNM from already-loaded atoms. Structure selection and file or
network IO should be performed by the caller.
"""
function GNM(
    name::AbstractString,
    atoms::AbstractVector;
    cutoff::Real=7.0,
    gamma::Real=1.0,
)
    isempty(atoms) &&
        throw(ArgumentError("atoms cannot be empty"))
    cutoff > 0 || throw(ArgumentError("cutoff must be > 0"))
    gamma > 0 || throw(ArgumentError("gamma must be > 0"))
    isfinite(cutoff) || throw(ArgumentError("cutoff must be finite"))
    isfinite(gamma) || throw(ArgumentError("gamma must be finite"))

    K = compute_kirchhoff(atoms; cutoff, gamma)
    coordinate_vectors = positions(atoms)
    coordinates = reduce(
        vcat,
        (reshape(collect(position), 1, 3) for position in coordinate_vectors),
    )
    return GNM(
        name,
        K,
        Matrix{Float64}(coordinates),
    )
end

"""
    compute_kirchhoff(atoms; cutoff=7.0, gamma=1.0)

Compute the Kirchhoff matrix for a given protein structure.

# Arguments
- `atoms`: Atomic coordinates or atoms accepted by `PDBTools.distance`.
- `cutoff`: The distance cutoff for defining contacts (default: 7.0 Å).
- `gamma`: Positive spring constant applied to each contact (default: 1.0).

# Returns
- The Kirchhoff matrix as a symmetric `Matrix{Float64}`.
"""
function compute_kirchhoff(
    atoms::AbstractVector;
    cutoff::Real=7.0,
    gamma::Real=1.0,
)
    isempty(atoms) && throw(ArgumentError("atoms cannot be empty"))
    cutoff > 0 || throw(ArgumentError("cutoff must be > 0"))
    gamma > 0 || throw(ArgumentError("gamma must be > 0"))
    isfinite(cutoff) || throw(ArgumentError("cutoff must be finite"))
    isfinite(gamma) || throw(ArgumentError("gamma must be finite"))

    n = length(atoms)
    K = zeros(Float64, n, n)

    for i in 1:n-1
        for j in i+1:n
            d = distance(atoms[i], atoms[j])
            if d <= cutoff
                K[i, j] = -gamma
                K[j, i] = -gamma
                K[i, i] += gamma
                K[j, j] += gamma
            end
        end
    end

    return K
end

"""
Compute the eigenvalues and eigenvectors of the Kirchhoff matrix.

# Arguments
- `K`: The Kirchhoff matrix.

# Returns
- A tuple `(eigenvalues, eigenvectors)` where `eigenvalues` is a vector of eigenvalues and `eigenvectors` is a matrix of eigenvectors.
"""
function compute_gnm_modes(K::AbstractMatrix{<:Real})
    size(K, 1) == size(K, 2) ||
        throw(ArgumentError("K must be a square matrix"))
    issymmetric(K) ||
        throw(ArgumentError("K must be symmetric"))

    F = eigen(Symmetric(Matrix{Float64}(K)))
    return F.values, F.vectors
end

"""
    compute_covariance(K; m=nothing)
    compute_covariance(model::GNM; m=nothing)

Compute the GNM covariance matrix from the `m` slowest nonzero modes.

When `m=nothing`, all available nonzero modes are used. The zero eigenvalue
corresponding to rigid translation is excluded. Eigenvectors in the covariance
are weighted by the inverse of their corresponding eigenvalues:

`C = V[:, mode_indices] * Diagonal(1 ./ eigenvalues[mode_indices]) * V[:, mode_indices]'`

The result is symmetric and positive semidefinite.
"""
function compute_covariance(K::AbstractMatrix{<:Real}; m::Union{Integer,Nothing}=nothing)
    eigenvalues, eigenvectors = compute_gnm_modes(K)
    scale = max(1.0, maximum(abs, eigenvalues))
    mode_indices = findall(eigenvalues .> 10 * eps(Float64) * scale)
    isempty(mode_indices) &&
        throw(ArgumentError("K has no nonzero modes"))

    if isnothing(m)
        selected_indices = mode_indices
    else
        m > 0 || throw(ArgumentError("m must be greater than zero"))
        m <= length(mode_indices) ||
            throw(ArgumentError("m exceeds the number of available nonzero modes"))
        selected_indices = mode_indices[1:m]
    end

    selected_eigenvalues = eigenvalues[selected_indices]
    selected_eigenvectors = eigenvectors[:, selected_indices]
    return Symmetric(
        selected_eigenvectors *
        Diagonal(1.0 ./ selected_eigenvalues) *
        selected_eigenvectors'
    )
end

compute_covariance(model::GNM; m::Union{Integer,Nothing}=nothing) =
    compute_covariance(model.kirchhoff; m=m)

"""
    predicted_bfactors(K; m=nothing, scale=8π^2 / 3)
    predicted_bfactors(model::GNM; m=nothing, scale=8π^2 / 3)

Predict per-node B-factors from the diagonal of the GNM covariance:

`B[i] = scale * covariance[i, i]`.

With `m=nothing`, all available nonzero modes contribute. Otherwise, the first
`m` slowest nonzero modes are used. The default scale converts isotropic
mean-square displacement to a B-factor for unit covariance units. A fitted
scale can absorb the spring constant, temperature, and coordinate conventions.
"""
function predicted_bfactors(
    K::AbstractMatrix{<:Real};
    m::Union{Integer,Nothing}=nothing,
    scale::Real=8π^2 / 3,
)
    scale >= 0 || throw(ArgumentError("scale must be >= 0"))
    isfinite(scale) || throw(ArgumentError("scale must be finite"))
    return Float64(scale) .* diag(Matrix(compute_covariance(K; m=m)))
end

predicted_bfactors(
    model::GNM;
    m::Union{Integer,Nothing}=nothing,
    scale::Real=8π^2 / 3,
) = predicted_bfactors(model.kirchhoff; m=m, scale=scale)

"""
    compute_hinge_sites(K; modes=nothing, threshold=0.5)
    compute_hinge_sites(model::GNM; modes=nothing, threshold=0.5)

Return indices of nodes that act as hinges in the selected slow GNM modes.

`modes=nothing` uses all nonzero modes. An integer uses the first `modes`
slow nonzero modes; a vector of integers selects 1-based positions among the
nonzero modes.

For each node and selected mode, the function measures the fraction of
neighboring graph edges across which the eigenvector sign changes. A node is
returned when this score is at least `threshold`, where `threshold` is between
0 and 1.
"""
function compute_hinge_sites(
    K::AbstractMatrix{<:Real};
    modes=nothing,
    threshold::Real=0.5,
)
    eigenvalues, eigenvectors = compute_gnm_modes(K)
    scale = max(1.0, maximum(abs, eigenvalues))
    nonzero_indices = findall(eigenvalues .> 10 * eps(Float64) * scale)
    isempty(nonzero_indices) &&
        throw(ArgumentError("K has no nonzero modes"))

    selected_indices = if isnothing(modes)
        nonzero_indices
    elseif modes isa Integer
        modes > 0 || throw(ArgumentError("modes must be greater than zero"))
        modes <= length(nonzero_indices) ||
            throw(ArgumentError("modes exceeds the number of available nonzero modes"))
        nonzero_indices[1:modes]
    elseif modes isa AbstractVector{<:Integer}
        isempty(modes) && throw(ArgumentError("modes cannot be empty"))
        all(modes .> 0) ||
            throw(ArgumentError("mode indices must be greater than zero"))
        maximum(modes) <= length(nonzero_indices) ||
            throw(ArgumentError("mode index exceeds the number of available nonzero modes"))
        nonzero_indices[modes]
    else
        throw(ArgumentError("modes must be nothing, an integer, or a vector of integers"))
    end

    0 <= threshold <= 1 ||
        throw(ArgumentError("threshold must be between 0 and 1"))
    isfinite(threshold) ||
        throw(ArgumentError("threshold must be finite"))

    n = size(K, 1)
    scores = zeros(Float64, n)

    for column in selected_indices
        mode = eigenvectors[:, column]
        sign_tolerance = 10 * eps(Float64) * max(1.0, maximum(abs, mode))

        for i in 1:n
            neighbors = findall(j -> j != i && K[i, j] != 0.0, 1:n)
            isempty(neighbors) && continue

            sign_change_count = count(neighbor -> begin
                vi = mode[i]
                vj = mode[neighbor]
                vi >= sign_tolerance && vj <= -sign_tolerance ||
                    vi <= -sign_tolerance && vj >= sign_tolerance
            end, neighbors)

            scores[i] += sign_change_count / length(neighbors)
        end
    end

    scores ./= length(selected_indices)
    return findall(scores .>= Float64(threshold))
end

compute_hinge_sites(model::GNM; modes=nothing, threshold::Real=0.5) =
    compute_hinge_sites(model.kirchhoff; modes=modes, threshold=threshold)

"""
    compute_cross_correlation(K; m=nothing)
    compute_cross_correlation(model::GNM; m=nothing)

Compute the node cross-correlation matrix from the GNM covariance:

`Cij / sqrt(Cii * Cjj)`

The result is symmetric, with diagonal entries equal to 1 and off-diagonal
entries in `[-1, 1]`. When `m=nothing`, all available nonzero modes are used.
"""
function compute_cross_correlation(
    K::AbstractMatrix{<:Real};
    m::Union{Integer,Nothing}=nothing,
)
    covariance = Matrix(compute_covariance(K; m=m))
    standard_deviation = sqrt.(max.(diag(covariance), 0.0))
    denominator = standard_deviation * transpose(standard_deviation)

    correlation = zeros(Float64, size(covariance))
    for i in axes(covariance, 1), j in axes(covariance, 2)
        correlation[i, j] = denominator[i, j] > eps(Float64) ?
                            clamp(covariance[i, j] / denominator[i, j], -1.0, 1.0) :
                            0.0
    end
    return Symmetric(correlation)
end

compute_cross_correlation(model::GNM; m::Union{Integer,Nothing}=nothing) =
    compute_cross_correlation(model.kirchhoff; m=m)

"""
    plot_cross_correlation(input; m=nothing, labels=nothing,
                           title="GNM cross-correlation",
                           savepath=nothing)

Plot a GNM cross-correlation matrix with CairoMakie and return
`(correlation, figure)`.

`input` may be a Kirchhoff matrix or a `GNM`. If `labels` is omitted, node
indices are used. PDBTools residue numbers can be supplied as labels.
"""
function plot_cross_correlation(
    input;
    m::Union{Integer,Nothing}=nothing,
    labels=nothing,
    title::AbstractString="GNM cross-correlation",
    savepath=nothing,
)
    correlation = input isa GNM ?
                  compute_cross_correlation(input; m=m) :
                  compute_cross_correlation(input; m=m)

    n = size(correlation, 1)
    if isnothing(labels)
        labels = string.(1:n)
    else
        length(labels) == n ||
            throw(ArgumentError("labels length must equal the matrix size"))
        labels = string.(labels)
    end

    figure = Figure(size=(800, 700))
    axis = Axis(
        figure[1, 1];
        title=title,
        xlabel="Node",
        ylabel="Node",
        xticks=(1:n, labels),
        yticks=(1:n, labels),
        xticklabelrotation=pi / 2,
    )
    heatmap = heatmap!(axis, correlation; colormap=:balance, colorrange=(-1, 1))
    Colorbar(figure[1, 2], heatmap; label="Correlation")
    isnothing(savepath) || CairoMakie.save(savepath, figure)

    return correlation, figure
end

"""
    generate_cross_correlation(name, atoms; cutoff=7.0, gamma=1.0,
                               m=nothing, title="GNM cross-correlation",
                               savepath=nothing)

Construct a GNM from already-loaded atoms, compute and plot its
cross-correlation matrix, and return `(correlation, figure, model)`.

Residue numbers from the selected PDBTools atoms are used as axis labels.
"""
function generate_cross_correlation(
    name::AbstractString,
    atoms::AbstractVector;
    cutoff::Real=7.0,
    gamma::Real=1.0,
    m::Union{Integer,Nothing}=nothing,
    title::AbstractString="GNM cross-correlation",
    savepath=nothing,
)
    model = GNM(name, atoms; cutoff=cutoff, gamma=gamma)
    labels = resnum.(atoms)
    correlation, figure = plot_cross_correlation(
        model;
        m=m,
        labels=labels,
        title=title,
        savepath=savepath,
    )
    return correlation, figure, model
end

"""
    plot_mode_shape(input, mode=1; show_hinges=false,
                    hinge_threshold=0.5, show_zero=true,
                    labels=nothing, label_step=1,
                    title=nothing, savepath=nothing)

Plot a single GNM mode shape. `input` may be a Kirchhoff matrix or a `GNM`.
`mode` is 1-based among the nonzero (slow) modes.

When `show_hinges=true`, nodes identified for the selected mode are marked
with red stars. `show_zero=true` draws a horizontal line at zero.
`label_step` controls the x-axis label interval; for example, `label_step=5`
shows every fifth label.

Returns `(shape, figure)`, where `shape` is the selected eigenvector.
"""
function plot_mode_shape(
    input,
    mode::Integer=1;
    show_hinges::Bool=false,
    hinge_threshold::Real=0.5,
    show_zero::Bool=true,
    labels=nothing,
    label_step::Integer=1,
    title=nothing,
    savepath=nothing,
)
    label_step > 0 ||
        throw(ArgumentError("label_step must be greater than zero"))
    K = input isa GNM ? input.kirchhoff : input
    eigenvalues, eigenvectors = compute_gnm_modes(K)
    scale = max(1.0, maximum(abs, eigenvalues))
    nonzero_indices = findall(eigenvalues .> 10 * eps(Float64) * scale)
    isempty(nonzero_indices) &&
        throw(ArgumentError("K has no nonzero modes"))
    mode > 0 || throw(ArgumentError("mode must be greater than zero"))
    mode <= length(nonzero_indices) ||
        throw(ArgumentError("mode exceeds the number of available nonzero modes"))

    selected_column = nonzero_indices[mode]
    shape = eigenvectors[:, selected_column]
    n = length(shape)

    if isnothing(labels)
        labels = string.(1:n)
    else
        length(labels) == n ||
            throw(ArgumentError("labels length must equal the mode size"))
        labels = string.(labels)
    end

    tick_indices = 1:label_step:n
    tick_labels = labels[tick_indices]

    plot_title = isnothing(title) ?
                 "GNM mode shape $mode (λ=$(round(eigenvalues[selected_column]; sigdigits=6)))" :
                 title

    figure = Figure(size=(900, 500))
    axis = Axis(
        figure[1, 1];
        title=plot_title,
        xlabel="Node",
        ylabel="Eigenvector component",
        xticks=(tick_indices, tick_labels),
    )
    lines!(axis, 1:n, shape; color=:steelblue, linewidth=2)
    scatter!(axis, 1:n, shape; color=:steelblue, markersize=8)

    show_zero && hlines!(axis, [0.0]; color=:gray, linestyle=:dash)

    if show_hinges
        hinges = compute_hinge_sites(
            K;
            modes=[mode],
            threshold=hinge_threshold,
        )
        if !isempty(hinges)
            scatter!(
                axis,
                hinges,
                shape[hinges];
                color=:red,
                marker=:star5,
                markersize=18,
            )
        end
    end

    isnothing(savepath) || CairoMakie.save(savepath, figure)
    return shape, figure
end

"""
    square_fluctuation(K, mode=1)
    square_fluctuation(model::GNM, mode=1)

Calculate mean-square fluctuations contributed by one slow GNM mode:

`fluctuation[i] = eigenvector[i, mode]^2 / eigenvalue[mode]`

`mode` is 1-based among the nonzero (slow) modes.
"""
function square_fluctuation(
    K::AbstractMatrix{<:Real},
    mode::Integer=1,
)
    eigenvalues, eigenvectors = compute_gnm_modes(K)
    scale = max(1.0, maximum(abs, eigenvalues))
    nonzero_indices = findall(eigenvalues .> 10 * eps(Float64) * scale)
    isempty(nonzero_indices) &&
        throw(ArgumentError("K has no nonzero modes"))
    mode > 0 || throw(ArgumentError("mode must be greater than zero"))
    mode <= length(nonzero_indices) ||
        throw(ArgumentError("mode exceeds the number of available nonzero modes"))

    selected_column = nonzero_indices[mode]
    eigenvalue = eigenvalues[selected_column]
    eigenvector = eigenvectors[:, selected_column]
    return eigenvector .^ 2 ./ eigenvalue
end

square_fluctuation(model::GNM, mode::Integer=1) =
    square_fluctuation(model.kirchhoff, mode)

"""
    plot_square_fluctuation(input, mode=1; show_hinges=false,
                            hinge_threshold=0.5, labels=nothing, label_step=1,
                            title=nothing, savepath=nothing)

Plot mean-square fluctuations for one slow GNM mode.

When `show_hinges=true`, hinge nodes are marked with red circles.
For mode k, the contribution is `eigenvector[i, k]^2 / eigenvalue[k]`.
`label_step` controls the x-axis label interval.
The function returns `(fluctuation, figure)`.
"""
function plot_square_fluctuation(
    input,
    mode::Integer=1;
    show_hinges::Bool=false,
    hinge_threshold::Real=0.5,
    labels=nothing,
    label_step::Integer=1,
    title=nothing,
    savepath=nothing,
)
    label_step > 0 ||
        throw(ArgumentError("label_step must be greater than zero"))
    K = input isa GNM ? input.kirchhoff : input
    fluctuation = square_fluctuation(K, mode)
    n = length(fluctuation)

    if isnothing(labels)
        labels = string.(1:n)
    else
        length(labels) == n ||
            throw(ArgumentError("labels length must equal the fluctuation size"))
        labels = string.(labels)
    end
    tick_indices = 1:label_step:n
    tick_labels = labels[tick_indices]

    eigenvalues, = compute_gnm_modes(K)
    scale = max(1.0, maximum(abs, eigenvalues))
    nonzero_indices = findall(eigenvalues .> 10 * eps(Float64) * scale)
    selected_eigenvalue = eigenvalues[nonzero_indices[mode]]

    plot_title = isnothing(title) ?
                 "GNM square fluctuations mode $mode (λ=$(round(selected_eigenvalue; sigdigits=6)))" :
                 title

    figure = Figure(size=(900, 500))
    axis = Axis(
        figure[1, 1];
        title=plot_title,
        xlabel="Node",
        ylabel="Square fluctuation",
        xticks=(tick_indices, tick_labels),
    )
    lines!(axis, 1:n, fluctuation; color=:steelblue, linewidth=2)
    scatter!(axis, 1:n, fluctuation; color=:steelblue, markersize=8)

    if show_hinges
        hinges = compute_hinge_sites(
            K;
            modes=[mode],
            threshold=hinge_threshold,
        )
        if !isempty(hinges)
            scatter!(
                axis,
                hinges,
                fluctuation[hinges];
                color=:red,
                marker=:circle,
                markersize=14,
            )
        end
    end

    isnothing(savepath) || CairoMakie.save(savepath, figure)
    return fluctuation, figure
end

"""
    plot_protein_mode(model, mode=1; displacement=5.0,
                      positive_color=:tomato, negative_color=:royalblue,
                      show_original=true, title=nothing, savepath=nothing)

Plot a PDBTools-selected protein chain in 3D and partition it into the
parts moving in opposite directions for a selected GNM mode.

The node eigenvector sign determines whether a segment belongs to the positive
or negative moving part. The two parts are separated along a principal axis of
the CA coordinates. Bold colored line segments represent the deformed chain;
the original chain can optionally be shown as a thin gray reference.

Returns `(shape, deformed_coordinates, figure)`.
"""
function plot_protein_mode(
    model::GNM,
    mode::Integer=1;
    displacement::Real=5.0,
    positive_color=:tomato,
    negative_color=:royalblue,
    show_original::Bool=true,
    title=nothing,
    savepath=nothing,
)
    size(model.coordinates, 1) == size(model.kirchhoff, 1) ||
        throw(ArgumentError("GNM coordinates and Kirchhoff matrix sizes differ"))
    displacement >= 0 || throw(ArgumentError("displacement must be >= 0"))
    isfinite(displacement) ||
        throw(ArgumentError("displacement must be finite"))

    eigenvalues, eigenvectors = compute_gnm_modes(model.kirchhoff)
    scale = max(1.0, maximum(abs, eigenvalues))
    nonzero_indices = findall(eigenvalues .> 10 * eps(Float64) * scale)
    isempty(nonzero_indices) &&
        throw(ArgumentError("GNM has no nonzero modes"))
    mode > 0 || throw(ArgumentError("mode must be greater than zero"))
    mode <= length(nonzero_indices) ||
        throw(ArgumentError("mode exceeds the number of available nonzero modes"))

    selected_column = nonzero_indices[mode]
    shape = eigenvectors[:, selected_column]
    sign_tolerance = 10 * eps(Float64) * max(1.0, maximum(abs, shape))

    coordinate_centers = [
        sum(model.coordinates[:, axis]) / size(model.coordinates, 1)
        for axis in 1:3
    ]
    centered = model.coordinates .- transpose(coordinate_centers)
    covariance = transpose(centered) * centered
    principal_eigenvalues, principal_eigenvectors =
        eigen(Symmetric(covariance))
    principal_axis = principal_eigenvectors[:, argmax(principal_eigenvalues)]
    principal_axis = principal_axis ./ norm(principal_axis)

    signs = [
        value >= sign_tolerance ? 1.0 :
        value <= -sign_tolerance ? -1.0 : 0.0
        for value in shape
    ]
    deformed = copy(model.coordinates)
    for i in axes(deformed, 1)
        deformed[i, :] .+= displacement * signs[i] * principal_axis
    end

    plot_title = isnothing(title) ?
                 "Protein motion in GNM mode $mode" :
                 title

    figure = CairoMakie.Figure(size=(900, 700))
    axis = CairoMakie.Axis3(
        figure[1, 1];
        title=plot_title,
        xlabel="x",
        ylabel="y",
        zlabel="z",
    )

    if show_original
        CairoMakie.lines!(
            axis,
            [
                CairoMakie.Point3f(
                    model.coordinates[i, 1],
                    model.coordinates[i, 2],
                    model.coordinates[i, 3],
                )
                for i in axes(model.coordinates, 1)
            ];
            color=:gray,
            linewidth=2,
        )
    end

    for i in 1:size(deformed, 1)-1
        midpoint_sign = signs[i] + signs[i + 1]
        segment_color = midpoint_sign >= 0 ? positive_color : negative_color
        CairoMakie.lines!(
            axis,
            [
                CairoMakie.Point3f(
                    deformed[i, 1],
                    deformed[i, 2],
                    deformed[i, 3],
                ),
                CairoMakie.Point3f(
                    deformed[i + 1, 1],
                    deformed[i + 1, 2],
                    deformed[i + 1, 3],
                ),
            ];
            color=segment_color,
            linewidth=7,
        )
    end

    CairoMakie.scatter!(
        axis,
        [
            CairoMakie.Point3f(
                deformed[i, 1],
                deformed[i, 2],
                deformed[i, 3],
            )
            for i in axes(deformed, 1)
        ];
        color=[sign >= 0 ? positive_color : negative_color for sign in signs],
        markersize=8,
    )

    isnothing(savepath) || CairoMakie.save(savepath, figure)
    return shape, deformed, figure
end

