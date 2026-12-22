
# ========== Symplectic ===========================
abstract type AbstractSymplectic end

# order and opt_scheme are also type parameters, and getproperty returns those, so that they
# are known to the compiler in tracking (e.g. the integrator chosen by order is type stable)
for name in (:DriftKick, :MatrixKick, :BendKick, :SolenoidKick)
@eval begin
  struct $name{O,S} <: AbstractSymplectic
    order::Int
    opt_scheme::Bool
    function $name(order, opt_scheme) 
      if !(order in (2, 4, 6, 8, 10))
        error(LazyString($name, " only supports orders 2, 4, 6, 8, and 10"))
      end
      return new{Int(order),Bool(opt_scheme)}(order, opt_scheme)
    end
  end
  $name(; order=4, opt_scheme=true) = $name(order, opt_scheme)
  Base.getproperty(tm::$name{O,S}, key::Symbol) where {O,S} = key === :order ? O : key === :opt_scheme ? S : getfield(tm, key)
  Base.show(io::IO, tm::$name) = print(io, $(string(name)), "(order=", tm.order, ", opt_scheme=", tm.opt_scheme, ")")
end
end

PROPS(::Type{<:AbstractSymplectic}) = OrderedDict{String,String}(
  "order" => "Order of the integrator, supported are orders 2, 4, 6, 8, and 10. Default is 4",
  "opt_scheme" => "If `true`, uses an optimized integration scheme, else uses the standard Yoshida scheme. Default is `true`",
)


"""
    DriftKick(; order=4, opt_scheme=true)

Symplectic integrator using a drift-kick Hamiltonian split.

## Properties
$(PROPSDOC(DriftKick))
"""
DriftKick

"""
    MatrixKick(; order=4, opt_scheme=true)

Symplectic integrator using a matrix-kick Hamiltonian split.

## Properties
$(PROPSDOC(MatrixKick))
"""
MatrixKick

"""
    BendKick(; order=4, opt_scheme=true)

Symplectic integrator using a bend-kick Hamiltonian split.

## Properties
$(PROPSDOC(BendKick))
"""
BendKick

"""
    SolenoidKick(; order=4, opt_scheme=true)

Symplectic integrator using a solenoid-kick Hamiltonian split.

## Properties
$(PROPSDOC(SolenoidKick))
"""
SolenoidKick


"""
    Implicit(; order=4, opt_scheme=true, use_newton=false)

Implicit symplectic integrator for arbitrary electromagnetic potentials.

## Properties
$(PROPSDOC(Implicit))
- `use_newton`: If `true`, Newton's method is used to solve the implicit step, else fixed point iteration is used. Default is `false`
"""
struct Implicit{O,S,N} <: AbstractSymplectic
  order::Int
  opt_scheme::Bool
  use_newton::Bool
  function Implicit(order, opt_scheme, use_newton) 
    if !(order in (2, 4, 6, 8, 10))
      error("Implicit only supports orders 2, 4, 6, 8, and 10")
    end
    return new{Int(order),Bool(opt_scheme),Bool(use_newton)}(order, opt_scheme, use_newton)
  end
end
Implicit(; order=4, opt_scheme=true, use_newton=false) = Implicit(order, opt_scheme, use_newton)
Base.getproperty(tm::Implicit{O,S,N}, key::Symbol) where {O,S,N} = key === :order ? O : key === :opt_scheme ? S : key === :use_newton ? N : getfield(tm, key)
Base.show(io::IO, tm::Implicit) = print(io, "Implicit(order=", tm.order, ", opt_scheme=", tm.opt_scheme, ", use_newton=", tm.use_newton, ")")


# ========== Exact ===========================
# For patches, maps, markers, thin elements


"""
    Exact()

Tracking method specifying "exact" transformations, e.g. patches, custom maps, 
thin multipoles, etc.
"""
struct Exact end

# ========== SaganCavity =====================

"""
    SaganCavity(; n_cells = -1, L_active = -1.0)

Integrator for RF cavities using the Sagan Cavity model.

## Properties
- `n_cells`: Number cells in the cavity. If negative, then the approximate half wavelength between cells is used, and if zero then a single kick is applied. Default is `-1`
- `L_active`: Active length of the cavity. If negative, then the element length is used. Default is `-1`
"""
Base.@kwdef struct SaganCavity
  n_cells::Int      = -1    # Negative => Use approx half wavelength between cells, Zero => single kick.
  L_active::Float64 = -1.0  # Negative => Use L as the active length.
end
Base.show(io::IO, tm::SaganCavity) = print(io, "SaganCavity(n_cells=", tm.n_cells, ", L_active=", tm.L_active, ")")

# ========== Explicit RK4 Tracking ==========
"""
    RK4()

Fourth order Runge Kutta integrator, not symplectic.
"""
struct RK4 end

# ========== Beam-beam ===========================
"""
    BeamBeamKick(; order=4, n_steps=10)

Explicit symplectic integrator for the weak-strong beam-beam interaction with a Gaussian strong
beam (`BeamBeamParams`), in a solenoid field if the element has one (`Ksol` or `Bsol`). It
integrates with `ζ = (s + ct)/2` as the independent variable, in which the particle crosses each
slice of the strong beam at a fixed `ζ` (J. P. Devlin and G. H. Hoffstaetter, "Higher-order
explicit symplectic integrators for weak-strong beam-beam simulations"), splitting the motion into
the exact motion in the solenoid (or drift) and the kicks of the strong beam.

The element is thin (`L = 0`), at the interaction point: the steps are not integrator steps of the
element (`n_steps` of the element is 1), and no callbacks are executed between them.

## Properties
- `order`: Order of the integrator, supported are orders 2, 4, 6, 8, and 10 (the optimized
  schemes, which stay inside the integration region). Default is `4`
- `n_steps`: Number of steps through the strong beam, of 1, 5, 13, 21, or 35 kicks each for orders
  2, 4, 6, 8, and 10. Default is `10`
"""
struct BeamBeamKick{O,N}
  order::Int
  n_steps::Int
  function BeamBeamKick(order, n_steps)
    order in (2, 4, 6, 8, 10) || error("BeamBeamKick only supports orders 2, 4, 6, 8, and 10")
    n_steps >= 1 || error("n_steps of BeamBeamKick must be >= 1")
    return new{Int(order),Int(n_steps)}(order, n_steps)
  end
end
BeamBeamKick(; order=4, n_steps=10) = BeamBeamKick(order, n_steps)
Base.show(io::IO, tm::BeamBeamKick) = print(io, "BeamBeamKick(order=", tm.order, ", n_steps=", tm.n_steps, ")")
