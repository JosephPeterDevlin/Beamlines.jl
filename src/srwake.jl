@kwdef mutable struct SRWakeParams{F,P,T} <: AbstractParams
  sr_wake_z::F        = nothing
  sr_wake_z_params::P = nothing
  sr_wake_sigma::T    = 0f0
  sr_wake_dt::T       = 0f0
  function SRWakeParams(sr_wake_z, sr_wake_z_params, sr_wake_sigma, sr_wake_dt)
    return new{typeof(sr_wake_z),typeof(sr_wake_z_params),promote_type(typeof(sr_wake_sigma),typeof(sr_wake_dt))}(
      sr_wake_z, sr_wake_z_params, sr_wake_sigma, sr_wake_dt)
  end
end

isactive(srwp::SRWakeParams) = !isnothing(srwp.sr_wake_z)

PROPS(::Type{SRWakeParams}) = OrderedDict{String,String}(
  "sr_wake_z"        => "Longitudinal monopole wake potential of the whole element [V/C] as a function `sr_wake_z(t)`, or `sr_wake_z(t, p)` if `sr_wake_z_params` is set to `p`, of the time `t` after the source particle [s]. Positive values are an energy loss. Default is `nothing` (no wake)",
  "sr_wake_z_params" => "Tuple of parameters passed to the `sr_wake_z` function. Default is `nothing`",
  "sr_wake_sigma"    => "Rms length of the Gaussian the wake is smoothed with [s]. Default is `0` (no smoothing)",
  "sr_wake_dt"       => "Spacing of the time grid on which the wake and the density of the bunch are computed [s], at most about `sr_wake_sigma/5`. It must be set",
)

"""
    SRWakeParams

Defines the short-range wakefields of an element: the forces of the particles of a bunch on each
other through the surroundings of the beam. Currently only the longitudinal monopole wake. A
particle at the time `t` sees the voltage

`V(t) = -Σ_k q_k*Ŵ(t - t_k)`

of the particles `k` of charge `q_k` at the times `t_k`, where `Ŵ` is `sr_wake_z` convolved with a
Gaussian of rms length `sr_wake_sigma`. This smoothing reduces the noise due to the number of
tracked particles, which is much smaller than that of the real bunch.

`sr_wake_z` is called at positive and negative times: a causal wake must return 0 for `t < 0` (the
particles ahead of the source). It is never called at `t = 0`, where it can be discontinuous or
have an integrable singularity such as `1/sqrt(t)`. A stronger one (the longitudinal resistive wall
wake, `d/dt` of `1/sqrt(t)`) has to be smoothed in the function itself, with `sr_wake_sigma = 0`.
It may be any function, e.g. one that interpolates a table (it runs on the CPU, also when tracking
on a GPU).

## Properties
$(PROPSDOC(SRWakeParams))

## Example
```julia
# A resonator: loss factor k = p[1]/2, angular frequency p[2]
wake(t, p) = t < 0 ? 0.0 : p[1]*cos(p[2]*t)
ele = Drift(L=1.0, sr_wake_z=wake, sr_wake_z_params=(1e13, 2pi*10e9), sr_wake_sigma=1e-12,
            sr_wake_dt=2e-13)
```
"""
SRWakeParams

@generated function deval(srwp::SRWakeParams{F,P}, c::Context=DEFAULT_CONTEXT) where {F,P<:Tuple}
    N = length(P.parameters)
    # Use getfield with literal integer arguments
    exprs = [:(deval(Base.getfield(srwp.sr_wake_z_params, $i), c)) for i in 1:N]
    return :(SRWakeParams(srwp.sr_wake_z, tuple($(exprs...)), deval(srwp.sr_wake_sigma, c),
                          deval(srwp.sr_wake_dt, c)))
end

@generated function scalarize(srwp::SRWakeParams{F,P}) where {F,P<:Tuple}
    N = length(P.parameters)
    # Use getfield with literal integer arguments
    exprs = [:(scalarize(Base.getfield(srwp.sr_wake_z_params, $i))) for i in 1:N]
    return :(SRWakeParams(srwp.sr_wake_z, tuple($(exprs...)), scalarize(srwp.sr_wake_sigma),
                          scalarize(srwp.sr_wake_dt)))
end

function Base.isapprox(a::SRWakeParams, b::SRWakeParams)
  return a.sr_wake_z == b.sr_wake_z &&
         (isnothing(a.sr_wake_z_params) || isnothing(b.sr_wake_z_params) ?
          a.sr_wake_z_params === b.sr_wake_z_params :
          all(a.sr_wake_z_params .≈ b.sr_wake_z_params)) &&
         a.sr_wake_sigma ≈ b.sr_wake_sigma &&
         a.sr_wake_dt    ≈ b.sr_wake_dt
end
