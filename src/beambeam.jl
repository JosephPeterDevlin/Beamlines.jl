@kwdef mutable struct BeamBeamParams{T} <: AbstractParams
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
  function BeamBeamParams(species_strong, args...)
    return new{promote_type(typeof.(args)...)}(species_strong, args...)
  end
end

Base.eltype(::BeamBeamParams{T}) where {T} = T
Base.eltype(::Type{BeamBeamParams{T}}) where {T} = T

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
)

"""
    BeamBeamParams

Defines the strong beam of a weak-strong beam-beam interaction: an ultrarelativistic Gaussian
bunch that moves in the `-s` direction along the axis of the element, without transverse coupling,
and is not changed by the tracked (weak) beam. Its center meets the reference particle at the
element (the interaction point). Its size at `s` from there is
`σ(s)^2 = σ^2*(1 - 2*α*(s/β) + (1 + α^2)*(s/β)^2)` in each plane (hourglass effect).

In a solenoid, the strong beam is also focused and rotated by the field, if its energy `E_strong`
is set. `β` and `α` are then those of the canonical coordinates, without coupling at the
interaction point.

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
         a.E_strong           ≈ b.E_strong
end
