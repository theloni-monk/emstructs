# Library for log-frequency-domain compact modeling of photonic devices
# Experiments{Sources -> Interfaces -> Devices}

module EMStructs
using Unitful, Random

export CoherentSource, SSSuperPosition, WaveState, 
        ConstantIndexMedium, DialectricMedium, 
        propagate, 
        combsource, 
        EMInterface, PhotonicDeviceSpec

mutable struct CoherentSource{L <: Unitful.Length}
    phase::Real # [0, 2pi] rad
    amplitude::Real # (-inf, inf) Volts
    wavelength::L # (0, inf)nm
end

# Steady State Superposition of Coherent Sources
SSSuperPosition = Vector{CoherentSource}
WaveState = Union{SSSuperPosition, CoherentSource}

abstract type EMMedium end # transmissable material
abstract type LinearMedium <: EMMedium end
abstract type NonlinearMedium <: EMMedium end
struct ConstantIndexMedium <: LinearMedium 
    n::Real
    gain::Real
end
function (m::ConstantIndexMedium)(lambda::Unitful.Length)::Complex
    m.n + (1-m.gain) * 1im
end
struct DialectricMedium  <: LinearMedium
    # vector of B, C resonance coeffs
    coeffs::Vector{Tuple{Real, Real}}
end

# function to compute refindex via sellmeier coeffs
function (d::DialectricMedium)(lambda::Unitful.Length)::Complex
    l = ustrip(lambda |> u"μm")
    eps = 0.0#1f-8
    sqrt(
        1 + sum(
        B*l^2/(l^2 - C + eps)
        for (B, C) in d.coeffs) 
        |> Complex )
end

Base.:+(s1::SSSuperPosition, s2::SSSuperPosition) = SSSuperPosition(collect(s for s in [s1;s2] if abs(s.amplitude) > 0))
#r1 exp(5jw + pi) * r2 exp(4jw + pi/2) = r1 * r2 exp(5)
Base.:*(s1::CoherentSource, s2::CoherentSource) = CoherentSource(
        s1.phase+s2.phase,
        s1.amplitude*s2.amplitude,
        1/(1/s1.wavelength+1/s2.wavelength)
)

# convolve freq elements to generate intermodulation products
Base.:*(s1::SSSuperPosition, s2::SSSuperPosition) = collect(
        s1[i]*s2[j] for j in axes(A,2), i in j+1:size(A,1)
)
# propagators
function propagate(s::CoherentSource, wg::LinearMedium, distance::Union{Unitful.Time, Unitful.Length})::CoherentSource
    s
end
function propagate(s::SSSuperPosition, wg::LinearMedium)::SSSuperPosition
    s
end



function combsource(centerwlen::L, numteeth::Int, toothfreqspacing::Frequency)::SSSuperPosition where {L <: Unitful.Length}
    collect(
        CoherentSource(  0, 1.0,
                            vacuumfreqtospace(1/transittime(centerwlen, centerwlen) + i*toothfreqspacing) 
        for i in floor(-numteeth/2):(numteeth-ceil(numteeth/2))
    ))
end


export vacuumfreqtospace, transittime, tdtrace, combtotimedomain, make_mux;

function vacuumfreqtospace(freq::Unitful.Frequency)
    Unitful.c / freq
end

# recover time period of one osc of light at a give wavelength in a given medium
function transittime(distance::Unitful.Length, wavelength::Unitful.Length, wg::LinearMedium)::Unitful.Time
    real(wg(wavelength))*(distance / Unitful.c) |> Unitful.Time
end
function transittime(distance::Unitful.Length, wavelength::Unitful.Length)::Unitful.Time
    transittime(distance, wavelength, ConstantIndexMedium(1.0, 1.0))
end

# time domain trace
function tdtrace(s::CoherentSource, wg::LinearMedium, tspan::Unitful.Time,  samplerate::Unitful.Frequency)
    trange = collect(LinRange(0.0u"s", tspan, ceil(Int, (tspan*samplerate))))
    efffreq = 2pi/transittime(s.wavelength, s.wavelength, wg)
    @. (1+imag(wg(s.wavelength))) * s.amplitude * sin(trange * efffreq + s.phase)
end

function tdtrace(sp::SSSuperPosition, 
                 wg::LinearMedium, 
                 tspan::Unitful.Time,  
                 samplerate::Unitful.Frequency;
                 reduction = x -> sum(x, init=zeros(size(x, 1))))
    # trange = collect(LinRange(0.0u"s", tspan, ceil(Int, (tspan*samplerate))))
    reduce(reduction, tdtrace(s, wg, tspan, samplerate) for s in sp)
end


# Bidirectional coupling junction
struct EMInterface
    scattermatrix::Matrix{Complex}
end

#WRITEME: coupler
function make_coupler(in_port) end

function make_mux(nports::UInt, outport::UInt; demux=false)::EMInterface 
    smat = zeros(Complex, nports, nports)
    if demux
        smat[:, outport] = 1/(nports - 1)
        smat[outport, :] = 0 # no self-reflectance
    else
        smat[outport, :] = 1/nports
        smat[:, outport] = 0 # same as above
    end
    EMInterface(smat) # returns constructed EMInterface
end

# Generic device
abstract type DeviceHyperParameters end
struct PhotonicDeviceSpec{P <: Unitful.Power, A <: Unitful.Area}
    insertionloss::P
    boundingarea::A # upperbound
    numports::UInt
    nsources::UInt
    param::DeviceHyperParameters
end

function concat_devices(cascade::Array{PhotonicDeviceSpec}, nport::UInt)::PhotonicDeviceSpec
    PhotonicDeviceSpec(
        product(d.insertionloss for d in cascade),
        sum(d.boundingarea for d in cascade),
        nport,
        sum(d.nsources for d in cascade),
        vec(device.param for device in cascade)
    )
end

end