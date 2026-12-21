# Lithium Diffusion and Stress in Silicon Battery Electrodes

Silicon can store a lot of lithium, which makes it a promising battery material, but it swells as lithium goes in. The swelling creates stress, and the stress changes how the lithium moves. The work is to modelling this feedback in a single silicon nanowire using the finite element method in Python with [Firedrake](https://www.firedrakeproject.org/).

I started from the model in the paper by Eidel and Ahmadi (see the reference at the end). In their simulations they leave out the fourth-order "gradient energy" terms for convenience. The question I am looking at now is:

> **When is the fourth-order term actually big enough to matter?**

This is a learning project, done in collaboration with Professor Masoud Ahmadi, one of the authors of the paper.

## Where I am

- [x] Pure diffusion (no stress)
- [x] Diffusion coupled with stress
- [x] Adding the fourth-order term
- [x] Changing the electrode radius $R$ and comparing it with the gradient length $l_c$


## The model

The total free energy has a chemical part, an elastic part and a gradient part:

$$
F=\int_V\left(f_c+f_u+\frac{k_c}{2}|\nabla c|^2\right)dV
$$

The last part says that sharp changes in concentration cost energy, and $k_c$ sets how much. Lithium then flows according to

$$
\mathbf J=-D\left[\nabla c-\frac{\Omega c}{R_gT}\nabla\sigma_h-\frac{k_c}{R_gT}\frac{c}{c_{\max}}\nabla(\nabla^2 c)\right],
\qquad
\frac{\partial c}{\partial t}=-\nabla\cdot\mathbf J
$$

The three terms are:

1. **Normal diffusion**, from high to low concentration.
2. **Stress**: lithium is pushed towards regions in tension ($\sigma_h$ is the hydrostatic stress).
3. **Gradient energy**, the one the paper drops. It already has three derivatives in the flux, so it becomes fourth order in the full equation.

The stress comes from solving mechanical equilibrium at the same time, with lithium causing a swelling strain:

$$
\nabla\cdot\boldsymbol\sigma=\mathbf 0,\qquad
\boldsymbol\sigma=\mathbb C:\left(\boldsymbol\varepsilon-\frac{\Omega(c-c_0)}{3}\mathbf I\right)
$$

**Main assumptions:** a long solid cylinder that is the same in every direction around its axis (so I only need a 1D mesh along the radius), small elastic strains, plane strain, constant temperature, an ideal free energy, and a surface that is held at $c_{\max}$.

### How I handled the fourth-order term

Standard finite elements can't take four derivatives directly. So I solve for one extra unknown, $w=\nabla^2 c$ (in scaled form), which splits the fourth-order equation into two second-order ones. This needs a second condition at the surface. The paper doesn't give one, so I assumed $w=0$ there.

I also raise the surface concentration gradually at the start instead of all at once, because a sudden jump made the concentration go negative and broke the solver.

## The gradient length

Comparing the gradient energy with the thermal energy $R_gT$ gives a length:

$$
l_c=\sqrt{\frac{k_c}{R_gT}}
$$

The paper gives no value for $k_c$, so I used $k_c=5.45\times10^{-15}$ J m²/mol, converted from the value in Chen et al. (2014) for silicon. At room temperature that gives $l_c\approx1.5$ nm.

If I scale the position by the radius ($x=r/R$) and the time by the diffusion time ($\tau=Dt/R^2$), then $k_c$ and $R$ only appear together as

$$
\left(\frac{l_c}{R}\right)^2=\frac{k_c}{R_gT R^2}
$$

So making the wire smaller does the same thing as making $k_c$ bigger. What matters is how the gradient length compares with the radius.

## Results: effect of the radius

I ran five radii with and without the fourth-order term. Each one is shown at the same scaled time, which is 10 s for the 100 nm wire.

![Concentration profiles for five radii, with and without the fourth-order term](size_effect/size_compare_minimal.png)

| $R$ (nm) | $l_c/R$ | Largest change in $c$ (% of $c_{\max}$) |
|---:|---:|---:|
| 100 | 0.01 | 0.02 |
| 20 | 0.07 | 0.3 |
| 5 | 0.30 | 3 |
| 2 | 0.74 | 10 |
| 1 | 1.48 | 22 |

![Largest difference between the two models against l_c/R](size_effect/size_compare_vs_lc_over_R.png)

What I take from this:

- **At 100 nm the term hardly does anything**, so leaving it out at that size looks reasonable.
- **It starts to be visible at around $l_c/R\approx0.3$**, which is $R\approx5$ nm for this $k_c$. Below that it clearly smooths the front and pushes it further in.
- The effect is largest early in charging and fades as the wire fills.

Part of the reason it takes such a small wire is the stress. For a cylinder, the stress term works like extra diffusion, $D(1+\Theta c)$ with $\Theta=\dfrac{2\Omega^2E}{9R_gT(1-\nu)}$. For silicon $\Theta c_{\max}\approx59$, so where the wire is nearly full, diffusion is about 60 times stronger and the gradient term has a lot to compete with.

### Where it starts to break down

Normal diffusion can never push the concentration below its starting value, but a fourth-order term can. In small wires there is a small dip just ahead of the front, and it gets deeper as $l_c/R$ grows. Up to the time shown above it stays positive. In longer runs with a separate finite volume code, it falls to about zero when the front reaches the centre, once $l_c/R$ is around 0.5 or more.

That is a problem because the gradient term is multiplied by $c$. If $c$ goes negative the term changes sign and starts making the profile rougher instead of smoother. Also, once $R$ is about the same size as $l_c$, the wire is only about ten atoms across, so I wouldn't trust a continuum model there anyway.

### Checks

- Two runs with different $k_c$ and $R$ but the same $l_c/R$ gave the same result, as the scaling says they should.
- For the 100 nm wire, refining the mesh and the time step converges, close to second order in space and first order in time.

## Potential next step(updated December 2026)

**Temperature.** $T$ appears in $l_c\propto1/\sqrt T$ and also in $\Theta$ and $D$, so I might vary it to see where the model breaks apart. From the formula, going from 250 K to 350 K only changes $l_c$ from about 1.6 to 1.4 nm, so temperature may turn out to be a weaker knob than radius.

**Non-ideal free energy.** Everything here uses an ideal free energy, where lithium always wants to spread out. A non-ideal one lets lithium atoms attract each other, so the material can split into lithium-rich and lithium-poor regions with a sharp boundary between them. I expect the fourth-order term to matter much more there, because it is what sets the width of that boundary.


To run the radius study you need Firedrake installed:

```
python size_effect/size_compare_minimal.py
```

## Parameters (silicon)

| Symbol | Meaning | Value |
|---|---|---|
| $E$ | Young's modulus | 80 GPa |
| $\nu$ | Poisson's ratio | 0.22 |
| $\Omega$ | Partial molar volume | $8.5\times10^{-6}$ m³/mol |
| $D$ | Diffusivity | $2.06\times10^{-18}$ m²/s |
| $T$ | Temperature | 298.15 K |
| $c_0$ | Starting concentration | 1 kmol/m³ |
| $c_{\max}$ | Surface concentration | 88.67 kmol/m³ |
| $k_c$ | Gradient energy coefficient | $5.45\times10^{-15}$ J m²/mol |

## References

- B. Eidel and M. Ahmadi, *Insights into the Interplay of Diffusion and Stress in the Intercalation Dynamics of a Li-Ion Battery Electrode by Phase-Field Finite Element Modeling*. Manuscript, 13 January 2020.
- L. Chen et al., *A phase-field model coupled with large elasto-plastic deformation: application to lithiated silicon electrodes*, J. Electrochem. Soc. 161 (2014) F3164. [doi:10.1149/2.0171411jes](https://doi.org/10.1149/2.0171411jes)
