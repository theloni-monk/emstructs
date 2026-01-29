# LightCmpctn
Light compaction

Psuedo-spectral compact modeling scheme for linear and nonlinear optical systems in (semi)classical regimes.

Inspired by https://github.com/alexsludds/photonflux

The core paradigm behind the simulator operation is Reactive Programming with the [Rocket.jl](https://github.com/ReactiveBayes/Rocket.jl) library. 

Instead of computing time-domain field values, each node in the simulation graph stores its field values as Observables. Each edge is a device that is represented as an Operator that takes in a description of field values, and outputs new values depending on its internal state.

The simulation is Psuedo-Spectral because it stores field states as a set of device modes, which are each composed of some set of free-space modes (complex exponentials).

Every device consists of a combination of a Junction and an Emitter. Junctions are S-matrices that represnent the linear interaction of a traveling wave. Emitters support nonlinearity by creating new 

The benefit of the reactive programming scheme is arbitrary scalability that is not restricted by memory accesses for large and highly redundant time-domain field value arrays. The computation is also very amenable to distributed and high-performance computing

time-dependent phenomena such as modulation, discontinuity, and finite travel time are modeled by every observable containing both its mode values and the proper time at which the node was excited.

This modeling scheme allows for different parts of the device to operate at different effective time discretizations. i.e. the output port can have a high time resolution with all intermediate ports being computed wrt that rate.

Features:
- [x] Unitful typing to eliminate possibility of unphysical simulations
- [x] Waveguide propagation with varied materials, linear dielectric
- [ ] Coherent sources, comb sources, linear and nonlinear detectors
- [ ] Custom plot visualization recipes
- [ ] Nonlinear propagation through Koopman-operator eigenfunction observables
- [ ] Variational error propagation (accounting for parameter tolerances, Poisson photoelectric noise, Gaussian thermal Johnson noise, and Poisson diode shot noise.)
- [ ] AWG-based time-varying modulation
- [ ] Arbitrary information encoding - decoding to compute BER in comm channels / bit resolution in analog compute
- [ ] Parameter sweep
- [ ] Parameter optimization
- [ ] Model-based characterization and calibration
- [ ] netlist injest
- [ ] Distributed computation for large-scale simulation
- [ ] General PDEs