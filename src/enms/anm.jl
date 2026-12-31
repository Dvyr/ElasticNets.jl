"""
Anisotropic Network Model (ANM) implementation for protein internal dynamics analysis.

Provides functions to compute the Hessian matrix, eigenvalues, and eigenvectors for a given protein structure.
"""

"""
    ANM

An anisotropic network model containing a descriptive name, Hessian matrix,
and node coordinates.

# Fields
- `name`: Descriptive name for the model.
- `hessian`: Symmetric `3n × 3n` Hessian matrix.
- `coordinates`: Node coordinates as an `n × 3` matrix.
"""
struct ANM{
    H<:AbstractMatrix{<:Real},
    C<:AbstractMatrix{<:Real},
}
    name::String
    hessian::H
    coordinates::C

    function ANM(
        name::AbstractString,
        hessian::H,
        coordinates::C,
    ) where {
        H<:AbstractMatrix{<:Real},
        C<:AbstractMatrix{<:Real},
    }
        size(coordinates, 2) == 3 ||
            throw(ArgumentError("coordinates must have three columns"))
        n = size(coordinates, 1)
        size(hessian) == (3n, 3n) ||
            throw(ArgumentError("hessian must have size 3n × 3n"))
        issymmetric(hessian) ||
            throw(ArgumentError("hessian must be symmetric"))
        all(isfinite, hessian) ||
            throw(ArgumentError("hessian must contain only finite values"))
        all(isfinite, coordinates) ||
            throw(ArgumentError("coordinates must contain only finite values"))

        return new{H,C}(String(name), hessian, coordinates)
    end
end

"""
    ANM(name, atoms; cutoff=15.0, gamma=1.0)

Construct an ANM from already-loaded atoms. Atom selection and structure IO
remain the caller's responsibility.
"""
function ANM(
    name::AbstractString,
    atoms::AbstractVector;
    cutoff::Real=15.0,
    gamma::Real=1.0,
)
    isempty(atoms) &&
        throw(ArgumentError("atoms cannot be empty"))

    coordinates = reduce(
        vcat,
        (reshape(collect(position), 1, 3) for position in positions(atoms)),
    )
    hessian = compute_hessian(atoms; cutoff=cutoff, gamma=gamma)
    return ANM(name, hessian, Matrix{Float64}(coordinates))
end

"""
    compute_hessian(atoms; cutoff=15.0, gamma=1.0)

Compute the `3n × 3n` ANM Hessian for `n` atoms or network nodes.

For a contact between nodes `i` and `j`, the directional spring block is
`gamma * (u * u')`, where `u` is the unit vector from node `i` to node `j`.
"""
function compute_hessian(
    atoms::AbstractVector;
    cutoff::Real=15.0,
    gamma::Real=1.0,
)
    isempty(atoms) && throw(ArgumentError("atoms cannot be empty"))
    cutoff > 0 || throw(ArgumentError("cutoff must be > 0"))
    gamma > 0 || throw(ArgumentError("gamma must be > 0"))
    isfinite(cutoff) || throw(ArgumentError("cutoff must be finite"))
    isfinite(gamma) || throw(ArgumentError("gamma must be finite"))

    n = length(atoms)
    hessian = zeros(Float64, 3n, 3n)

    for i in 1:n-1
        for j in i+1:n
            displacement = collect(position(atoms[j])) - collect(position(atoms[i]))
            distance_ij = norm(displacement)
            if distance_ij <= cutoff
                distance_ij > 0 ||
                    throw(ArgumentError("contacting nodes cannot occupy the same position"))
                block = Float64(gamma) *
                    (displacement / distance_ij) *
                    transpose(displacement / distance_ij)
                rows_i = 3i-2:3i
                rows_j = 3j-2:3j

                hessian[rows_i, rows_i] .+= block
                hessian[rows_j, rows_j] .+= block
                hessian[rows_i, rows_j] .-= block
                hessian[rows_j, rows_i] .-= block
            end
        end
    end

    return hessian
end

"""
    compute_anm_modes(H)
    compute_anm_modes(model::ANM)

Return the eigenvalues and eigenvectors of a symmetric ANM Hessian.
"""
function compute_anm_modes(hessian::AbstractMatrix{<:Real})
    size(hessian, 1) == size(hessian, 2) ||
        throw(ArgumentError("hessian must be a square matrix"))
    size(hessian, 1) % 3 == 0 ||
        throw(ArgumentError("hessian size must be divisible by three"))
    issymmetric(hessian) ||
        throw(ArgumentError("hessian must be symmetric"))
    decomposition = eigen(Symmetric(Matrix{Float64}(hessian)))
    return decomposition.values, decomposition.vectors
end

compute_anm_modes(model::ANM) = compute_anm_modes(model.hessian)

function _anm_nonzero_modes(hessian; m=nothing)
    eigenvalues, eigenvectors = compute_anm_modes(hessian)
    scale = max(1.0, maximum(abs, eigenvalues))
    nonzero = findall(eigenvalues .> 10 * eps(Float64) * scale)
    isempty(nonzero) &&
        throw(ArgumentError("hessian has no nonzero modes"))

    if isnothing(m)
        return eigenvalues, eigenvectors, nonzero
    end

    m > 0 || throw(ArgumentError("m must be greater than zero"))
    m <= length(nonzero) ||
        throw(ArgumentError("m exceeds the number of available nonzero modes"))
    return eigenvalues, eigenvectors, nonzero[1:m]
end

"""
    compute_anm_covariance(hessian; m=nothing)
    compute_covariance(model::ANM; m=nothing)

Compute the `3n × 3n` covariance from the slowest non-rigid ANM modes.
"""
function compute_anm_covariance(
    hessian::AbstractMatrix{<:Real};
    m::Union{Integer,Nothing}=nothing,
)
    eigenvalues, eigenvectors, selected = _anm_nonzero_modes(hessian; m=m)
    return Symmetric(
        eigenvectors[:, selected] *
        Diagonal(1.0 ./ eigenvalues[selected]) *
        eigenvectors[:, selected]'
    )
end

compute_covariance(model::ANM; m::Union{Integer,Nothing}=nothing) =
    compute_anm_covariance(model.hessian; m=m)

"""
    square_fluctuation(model::ANM, mode=1)

Return the Cartesian mean-square fluctuation of every ANM node for one mode.
"""
function square_fluctuation(model::ANM, mode::Integer=1)
    eigenvalues, eigenvectors, selected = _anm_nonzero_modes(model.hessian)
    mode > 0 || throw(ArgumentError("mode must be greater than zero"))
    mode <= length(selected) ||
        throw(ArgumentError("mode exceeds the number of available nonzero modes"))

    column = selected[mode]
    vectors = reshape(eigenvectors[:, column], 3, size(model.coordinates, 1))
    return vec(sum(abs2, vectors; dims=1)) ./ eigenvalues[column]
end

"""
    compute_anm_cross_correlation(hessian; m=nothing)
    compute_anm_cross_correlation(model::ANM; m=nothing)

Compute node cross-correlations by contracting each `3 × 3` covariance block
to its trace.
"""
function compute_anm_cross_correlation(
    hessian::AbstractMatrix{<:Real};
    m::Union{Integer,Nothing}=nothing,
)
    covariance = Matrix(compute_anm_covariance(hessian; m=m))
    n = size(hessian, 1) ÷ 3
    scalar_covariance = Matrix{Float64}(undef, n, n)

    for i in 1:n
        rows_i = 3i-2:3i
        for j in 1:n
            rows_j = 3j-2:3j
            scalar_covariance[i, j] = tr(covariance[rows_i, rows_j])
        end
    end

    diagonal = sqrt.(diag(scalar_covariance))
    all(diagonal .> 0) ||
        throw(ArgumentError("covariance has nodes with zero fluctuation"))
    correlation = scalar_covariance ./ (diagonal * transpose(diagonal))
    correlation = (correlation + transpose(correlation)) ./ 2
    for i in 1:n
        correlation[i, i] = 1.0
    end
    return correlation
end

compute_anm_cross_correlation(
    model::ANM;
    m::Union{Integer,Nothing}=nothing,
) = compute_anm_cross_correlation(model.hessian; m=m)

"""
    plot_anm_mode(model, mode=1; displacement=1.0, show_original=true,
                  title=nothing, savepath=nothing)

Plot a directional ANM deformation. Eigenvector displacements are normalized
so the largest node displacement has magnitude `displacement`.
"""
function plot_anm_mode(
    model::ANM,
    mode::Integer=1;
    displacement::Real=1.0,
    show_original::Bool=true,
    title=nothing,
    savepath=nothing,
)
    displacement >= 0 ||
        throw(ArgumentError("displacement must be >= 0"))
    isfinite(displacement) ||
        throw(ArgumentError("displacement must be finite"))

    _, eigenvectors, selected = _anm_nonzero_modes(model.hessian)
    mode > 0 || throw(ArgumentError("mode must be greater than zero"))
    mode <= length(selected) ||
        throw(ArgumentError("mode exceeds the number of available nonzero modes"))

    directions = transpose(
        reshape(eigenvectors[:, selected[mode]], 3, size(model.coordinates, 1))
    )
    maximum_length = maximum(norm, eachrow(directions))
    maximum_length > 0 ||
        throw(ArgumentError("selected mode has zero displacement"))
    deformed = Matrix{Float64}(model.coordinates) .+
        Float64(displacement) .* directions ./ maximum_length

    figure = Figure(size=(900, 700))
    axis = Axis3(
        figure[1, 1];
        title=isnothing(title) ? "ANM mode $mode" : title,
        xlabel="x",
        ylabel="y",
        zlabel="z",
    )
    if show_original
        lines!(
            axis,
            model.coordinates[:, 1],
            model.coordinates[:, 2],
            model.coordinates[:, 3];
            color=:gray,
            linewidth=2,
        )
    end
    lines!(
        axis,
        deformed[:, 1],
        deformed[:, 2],
        deformed[:, 3];
        color=:tomato,
        linewidth=4,
    )
    isnothing(savepath) || CairoMakie.save(savepath, figure)

    return Matrix(directions), deformed, figure
end

