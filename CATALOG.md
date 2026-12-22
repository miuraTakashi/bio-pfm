# BPFM model catalog

Curated entries in **Biological Pattern Formation Models (BPFM)**.
Each row is Status = `published` in the Lab model list.
The models were devised by the original authors listed below; BPFM
re-implements them and explains their analysis.

Count: **45** models.

| model_id | original model | mathematical class | biological context | BPFM path |
|----------|----------------|-------------------|--------------------|-----------|
| `fitz_hugh_nagumo` | FitzHugh (1961); Nagumo, Arimoto & Yoshizawa (1962) | ODE | Excitable ODE | `models/0_ode/fitz_hugh_nagumo` |
| `lorentz_attractor` | Lorenz (1963) | ODE | Chaos | `models/0_ode/lorentz_attractor` |
| `ornstein_uhlenbeck_process` | Uhlenbeck & Ornstein (1930) | ODE | Stochastic ODE | `models/0_ode/ornstein_uhlenbeck_process` |
| `simple_oscillator` | classical harmonic oscillator (textbook result) | ODE | Simple oscillator | `models/0_ode/simple_oscillator` |
| `fhn_excitable_media_1d` | FitzHugh (1961); Nagumo, Arimoto & Yoshizawa (1962) | Diffusion term | Heart / nerve | `models/1_continuous_scheme/1_1_diffusion_term/fhn/fhn_excitable_media_1d` |
| `fhn_excitable_media_2d` | FitzHugh (1961); Nagumo, Arimoto & Yoshizawa (1962) | Diffusion term | Heart | `models/1_continuous_scheme/1_1_diffusion_term/fhn/fhn_excitable_media_2d` |
| `fisher_1d` | Fisher (1937); Kolmogorov, Petrovskii & Piskunov (1937) | Diffusion term | Invasion | `models/1_continuous_scheme/1_1_diffusion_term/fisher/fisher_1d` |
| `fisher_2d` | Fisher (1937); Kolmogorov, Petrovskii & Piskunov (1937) | Diffusion term | Invasion | `models/1_continuous_scheme/1_1_diffusion_term/fisher/fisher_2d` |
| `gray_scott_1d` | Gray–Scott model; 1D dynamics after Nishiura & Ueyama (1999) | Diffusion term | Gray–Scott | `models/1_continuous_scheme/1_1_diffusion_term/gray_scott/gray_scott_1d` |
| `gray_scott_2d` | Gray–Scott model; 2D classification after Pearson (1993) | Diffusion term | Gray–Scott | `models/1_continuous_scheme/1_1_diffusion_term/gray_scott/gray_scott_2d` |
| `mimura_bacterial_colony` | Mimura, Sakaguchi & Matsushita (2000) | Diffusion term | Bacterial colony | `models/1_continuous_scheme/1_1_diffusion_term/mimura_bacterial_colony` |
| `morphogen_gradient` | Wolpert (1969) | Diffusion term | Morphogen gradient | `models/1_continuous_scheme/1_1_diffusion_term/morphogen_gradient` |
| `nematic_tensor` | Landau–de Gennes theory (de Gennes & Prost 1993) | Diffusion term | Cytoskeleton | `models/1_continuous_scheme/1_1_diffusion_term/nematic_tensor` |
| `phase_field_branching` | Kobayashi (1993) | Diffusion term | Lung | `models/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_branching` |
| `phase_field_interdigitation` | Miura et al. (2009); Yoshimura et al. (2016) | Diffusion term | Suture | `models/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_interdigitation` |
| `turing_1d` | Turing (1952); Gierer & Meinhardt (1972) | Diffusion term | Animal coat marking etc. | `models/1_continuous_scheme/1_1_diffusion_term/turing/turing_1d` |
| `turing_2d` | Turing (1952); Gierer & Meinhardt (1972) | Diffusion term | Animal coat marking etc. | `models/1_continuous_scheme/1_1_diffusion_term/turing/turing_2d` |
| `turing_3d` | Turing (1952); 3D patterns after Shoji et al. (2007) | Diffusion term | Animal coat marking etc. | `models/1_continuous_scheme/1_1_diffusion_term/turing/turing_3d` |
| `turing_domain_growth` | Turing (1952); Gierer & Meinhardt (1972); Kondo & Asai (1995) | Diffusion term | Domain growth | `models/1_continuous_scheme/1_1_diffusion_term/turing/turing_domain_growth` |
| `wavetrain` | Kawamura et al. (2021) | Diffusion term | Seminiferous tubule | `models/1_continuous_scheme/1_1_diffusion_term/wavetrain` |
| `flow` | Navier–Stokes equations; scheme after Harlow & Welch (1965) and Chorin (1968) | Advection term | Blood vessel / flow demo | `models/1_continuous_scheme/1_2_advection_term/flow` |
| `keller_segel` | Keller & Segel (1970) | Advection term | Bacteria cluster | `models/1_continuous_scheme/1_2_advection_term/keller_segel` |
| `mechanochemical_model` | mechanochemical model framework (Murray 2003) | Advection term | Limb skeletogenesis | `models/1_continuous_scheme/1_2_advection_term/mechanochemical_model` |
| `cahn_hilliard_coarsening` | Cahn & Hilliard (1958) | Biharmonic term | Phase separation | `models/1_continuous_scheme/1_3_biharmonic_term/cahn_hilliard/cahn_hilliard_coarsening` |
| `euler_bernoulli_buckling` | Euler–Bernoulli beam theory; morphoelastic rods after Goldstein & Goriely (2006) | Biharmonic term | Epithelial sheet | `models/1_continuous_scheme/1_3_biharmonic_term/euler_bernoulli_buckling` |
| `swift_hohenberg_1d` | Swift & Hohenberg (1977) | Biharmonic term | Swift–Hohenberg | `models/1_continuous_scheme/1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_1d` |
| `swift_hohenberg_2d` | Swift & Hohenberg (1977) | Biharmonic term | Swift–Hohenberg | `models/1_continuous_scheme/1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_2d` |
| `swift_hohenberg_3d` | Swift & Hohenberg (1977) | Biharmonic term | Swift–Hohenberg | `models/1_continuous_scheme/1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_3d` |
| `amari_neural_field` | Amari (1977) | Nonlocal term | Neural excitation | `models/1_continuous_scheme/1_4_nonlocal_term/amari_neural_field` |
| `armstrong_1d` | Armstrong, Painter & Sherratt (2006) | Nonlocal term | Cell sorting | `models/1_continuous_scheme/1_4_nonlocal_term/armstrong/1d` |
| `kt` | Kondo (2017) | Nonlocal term | Animal coat marking | `models/1_continuous_scheme/1_4_nonlocal_term/kt` |
| `edwards_wilkinson` | Edwards & Wilkinson (1982) | Stochastic term | Cell colony shape | `models/1_continuous_scheme/1_5_stochastic_term/edwards_wilkinson` |
| `kpz` | Kardar, Parisi & Zhang (1986) | Stochastic term | Cell colony shape | `models/1_continuous_scheme/1_5_stochastic_term/kpz` |
| `cellular_automata` | Wolfram (1983) | Lattice based | Shell pigmentation etc. | `models/2_discrete_scheme/2_1_lattice_base/cellular_automata` |
| `cellular_potts_cell_sorting` | Graner & Glazier (1992) | Lattice based | Cell sorting | `models/2_discrete_scheme/2_1_lattice_base/cellular_potts_cell_sorting` |
| `delta_notch` | Collier, Monk, Maini & Lewis (1996) | Lattice based | Lateral inhibition | `models/2_discrete_scheme/2_1_lattice_base/delta_notch` |
| `dla` | Witten & Sander (1981) | Lattice based | Coral reef etc. | `models/2_discrete_scheme/2_1_lattice_base/dla` |
| `eden` | Eden (1961) | Lattice based | Tumor | `models/2_discrete_scheme/2_1_lattice_base/eden` |
| `kawasaki_ising_cell_sorting` | Mochizuki, Iwasa & Takeda (1996) | Lattice based | Cell sorting | `models/2_discrete_scheme/2_1_lattice_base/kawasaki_ising_cell_sorting` |
| `chaplain_anderson` | Anderson & Chaplain (1998) | Particle base | Angiogenesis | `models/2_discrete_scheme/2_2_particle_base/chaplain_anderson` |
| `diffusion_particle` | Einstein (1905) | Particle base | Cell migration | `models/2_discrete_scheme/2_2_particle_base/diffusion_particle` |
| `swarm_oscillators` | Iwasa, Iida & Tanaka (2012) | Particle base | Collective migration | `models/2_discrete_scheme/2_2_particle_base/swarm_oscillators` |
| `vicsek_model` | Vicsek et al. (1995) | Particle base | Collective cell migration | `models/2_discrete_scheme/2_2_particle_base/vicsek_model` |
| `honda_vertex_dynamics` | Nagai & Honda (2001) | Edge base | Epithelial cell shape | `models/2_discrete_scheme/2_3_edge_base/honda_vertex_dynamics` |
| `l_system` | Lindenmayer (1968) | Edge base | Branched structure | `models/2_discrete_scheme/2_3_edge_base/l_system` |

Per-model equations, parameters, and literature: `{model_id}.md` in each folder.

