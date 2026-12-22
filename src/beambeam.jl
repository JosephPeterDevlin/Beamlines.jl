@kwdef mutable struct BeamBeamParams{T,C} <: AbstractParams
  species_strong::Species = Species()
  n_particles_strong::T   = 0f0
  sigma_x_strong::T       = 0f0
  sigma_y_strong::T       = 0f0
  sigma_z_strong::T       = 0f0
  beta_x_strong::T        = Inf32
  beta_y_strong::T        = Inf32
  alpha_x_strong::T       = 0f0
  alpha_y_strong::T       = 0f0
  E_strong::T             = Inf32
  covariance_strong::C    = nothing
  function BeamBeamParams(species_strong, n_particles_strong, sigma_x_strong, sigma_y_strong,
                          sigma_z_strong, beta_x_strong, beta_y_strong, alpha_x_strong,
                          alpha_y_strong, E_strong, covariance_strong=nothing)
    args = (n_particles_strong, sigma_x_strong, sigma_y_strong, sigma_z_strong, beta_x_strong,
            beta_y_strong, alpha_x_strong, alpha_y_strong, E_strong)
    cov = _covariance_strong(covariance_strong)
    return new{promote_type(typeof.(args)...),typeof(cov)}(species_strong, args..., cov)
  end
end

# (immutable, also so that nothing is shared with the matrix it is set from)
_covariance_strong(cov) = cov # nothing, or a DefExpr of a matrix
function _covariance_strong(cov::AbstractMatrix)
  size(cov) == (4, 4) || error(lazy"covariance_strong must be a 4x4 matrix, got a matrix of size $(size(cov))")
  return SMatrix{4,4}(cov)
end

Base.eltype(::BeamBeamParams{T}) where {T} = T
Base.eltype(::Type{<:BeamBeamParams{T}}) where {T} = T

isactive(bbp::BeamBeamParams) = (bbp.n_particles_strong != 0)

PROPS(::Type{BeamBeamParams}) = OrderedDict{String,String}(
  "species_strong"     => "`Species` of the strong beam, whose charge sets the sign of the force",
  "n_particles_strong" => "Number of particles in the strong bunch. If `0` (default), there is no beam-beam interaction",
  "sigma_x_strong"     => "Horizontal rms size of the strong beam at the interaction point [m]",
  "sigma_y_strong"     => "Vertical rms size of the strong beam at the interaction point [m]",
  "sigma_z_strong"     => "Rms bunch length of the strong beam [m]",
  "beta_x_strong"      => "Horizontal beta function of the strong beam at the interaction point [m]. Default is `Inf` (constant size, no hourglass effect)",
  "beta_y_strong"      => "Vertical beta function of the strong beam at the interaction point [m]. Default is `Inf` (constant size, no hourglass effect)",
  "alpha_x_strong"     => "Horizontal `-(dβ/ds)/2` of the strong beam at the interaction point, with `s` the direction of the tracked beam. Default is `0` (waist)",
  "alpha_y_strong"     => "Vertical `-(dβ/ds)/2` of the strong beam at the interaction point, with `s` the direction of the tracked beam. Default is `0` (waist)",
  "E_strong"           => "Total energy of the particles of the strong beam [eV], for the effect of a solenoid (`Ksol` or `Bsol` of the element) on its size. Default is `Inf` (no effect)",
  "covariance_strong"  => "4x4 covariance matrix of `(x, dx/ds, y, dy/ds)` of the strong beam at the interaction point, with `s` the direction of the tracked beam, for a strong beam with transverse coupling. It replaces `sigma_x_strong`, `sigma_y_strong`, and the `beta`s and `alpha`s, which must not be set. Default is `nothing`",
)

"""
    BeamBeamParams

Defines the strong beam of a weak-strong beam-beam interaction: an ultrarelativistic Gaussian
bunch that moves in the `-s` direction along the axis of the element, and is not changed by the tracked (weak) beam. Its center meets the reference particle at the
element (the interaction point). Its transverse
distribution is given in one of two ways:

- Without coupling, by the size `σ` in each plane at the interaction point and the Twiss parameters
  there. The size at `s` is `σ(s)^2 = σ^2*(1 - 2*α*(s/β) + (1 + α^2)*(s/β)^2)` (hourglass effect).
- In general, by `covariance_strong`, the covariance matrix `Σ` of `(x, dx/ds, y, dy/ds)`. The
  covariance of e.g. `x` and `y` at `s` is `Σ[1,3] + (Σ[1,4] + Σ[2,3])*s + Σ[2,4]*s^2`: the strong beam
  can be tilted, and the tilt can change along it. The case without coupling is
  `Σ = σ^2*[1 -α/β; -α/β (1 + α^2)/β^2]` in each plane.

All of these are in the coordinates `(x, y, s)` of the tracked beam. If the strong beam is known in
its own coordinates, with `s` along its motion and the same `y`, its `x` and `dy/ds` change sign:
`Σ = R*Σ_own*R'` with `R = Diagonal([-1, 1, 1, -1])` (and each `α` changes sign).

In a solenoid, the strong beam is also focused and rotated by the field, if its energy `E_strong`
is set. `β`, `α`, and `covariance_strong` are then those of the canonical coordinates (`dx/ds` is the
canonical momentum over the longitudinal momentum).

An offset, a crossing angle, or a tilt of the strong beam is that of the element (see
`AlignmentParams`).

## Properties
$(PROPSDOC(BeamBeamParams))
"""
BeamBeamParams

function Base.isapprox(a::BeamBeamParams, b::BeamBeamParams)
  return a.species_strong     == b.species_strong &&
         a.n_particles_strong ≈ b.n_particles_strong &&
         a.sigma_x_strong     ≈ b.sigma_x_strong &&
         a.sigma_y_strong     ≈ b.sigma_y_strong &&
         a.sigma_z_strong     ≈ b.sigma_z_strong &&
         a.beta_x_strong      ≈ b.beta_x_strong &&
         a.beta_y_strong      ≈ b.beta_y_strong &&
         a.alpha_x_strong     ≈ b.alpha_x_strong &&
         a.alpha_y_strong     ≈ b.alpha_y_strong &&
         a.E_strong           ≈ b.E_strong &&
         (isnothing(a.covariance_strong) || isnothing(b.covariance_strong) ?
          a.covariance_strong === b.covariance_strong :
          a.covariance_strong ≈ b.covariance_strong)
end
