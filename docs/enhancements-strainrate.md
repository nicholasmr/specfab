# Isotropic strain-rate enhancement

A popular approach for approximating the effect of CPO development on polycrystal viscosity is by parameterizing it in terms of the average resolved shear stress (RSS) on the easy slip system of grains. That is, by parameterizing it in terms of the average Schmid factor contracted with the imposed stress, often simplified by taking the stress to be homogeneous over the polycrystal. The forward power-law rheology is then 

$$
\begin{align}
{\dot{\boldsymbol\epsilon}} = \eta^{-1} {\boldsymbol\tau}
,\qquad
\eta^{-1} =  E(\langle \tau_{\rm RSS}^k \rangle) A \left(\frac{{\boldsymbol\tau}:{\boldsymbol\tau}}{2}\right)^{(n-1)/2} 
,
\end{align}
$$
where $E$ is the CPO-induced enhancement of the isotropic flow-rate factor $A$, and $\langle \tau_{\rm RSS}^k \rangle$ is the RSS to the $k$-th power, averaged over the polycrystal.

### CAFFE method

The *CAFFE* method for glacier ice (Placidi et al., 2010) proposes a simple functional relationship between $E$ and the average RSS squared (i.e., $k=2$), normalized by the RSS squared of isotropic ice, referred to as the average grain deformability:

$$
\langle D \rangle = \frac{\langle \tau^2_\mathrm{RSS} \rangle }{\langle \tau^2_\mathrm{RSS} \rangle_\mathrm{iso}} = \frac{({\boldsymbol\tau}\cdot{\boldsymbol\tau}):{\bf n}^2 - {\boldsymbol\tau}:{\bf n}^4:{\boldsymbol\tau}}{{\boldsymbol\tau}:{\boldsymbol\tau}/5},
$$

where ${\bf n}$ is an arbitrary slip-plane normal ($c$-axis for ice). For isotropic ice ${\langle D \rangle}=1$, whereas ${\langle D \rangle}=0$ and ${\langle D \rangle}=5/2$ for compression and shear of a perfect pole (unidirectional) CPO, respectively. 

The *CAFFE* method recognizes that other (harder) slip systems must accommodate bulk deformation when grains orientations are unfavorable for deformation by easy glide (i.e., the strain-rate is never zero, albeit it can be very small). Further, it notes that the deformability tends asymptotically to ${\langle D \rangle}=5/2$ under stress homogenization for a unidirectional CPO perfectly aligned with the bulk shear plane. Both are resolved by writing $E$ as a semi-emperical function of the average deformability:

$$
E({\langle D \rangle}) 
= 
\begin{cases}
a_0{\langle D \rangle}^{\gamma} + b_0 &\text{for}\quad 0 \leq {\langle D \rangle} \leq 1
\\
a_1{\langle D \rangle}^2 + b_1 &\text{for}\quad 1 < {\langle D \rangle} \leq 5/2
\end{cases}
,
\label{eqn:E_CAFFE}
$$

where $a_i$, $b_i$, and $\gamma$ are free parameters that must be chosen such that 

$$
E(0) = E_{\rm min} ,\quad E(1) = 1 ,\quad E(5/2) = E_{\rm max}.
$$

Here, $E_{\rm min}$ is the minimum enhancement possible when compressing a single-maximum CPO, and $E_{\rm max}$ is the maximum enhancement possible for a single-maximum CPO favorably aligned for shear. Solving for the parameters, gives

$$
\begin{align}
E({\langle D \rangle}) 
= 
\begin{cases}
(1-E_{\rm min}){\langle D \rangle}^{\gamma} + E_{\rm min} &\text{for}\quad 0 \leq {\langle D \rangle} \leq 1
\\
\dfrac{(E_{\rm max}-1){\langle D \rangle}^2 + (5/2)^2-E_{\rm max}}{(5/2)^2-1} &\text{for}\quad 1 < {\langle D \rangle} \leq 5/2
\end{cases}
,
\end{align}
$$

where the exponent that fulfils $C^1$ continuity at ${\langle D \rangle}=1$ is 

$$
\begin{align}
\gamma = -\frac{8}{21} \frac{E_{\rm max}-1}{E_{\rm min}-1} . 
\end{align}
$$

The CAFFE method thus semi-emperically rescales the average basal RSS so that both very soft and hard mechanical behaviour can be modelled, depending on loading direction. In this sense, the CAFFE method give rise to a genuinely anisotropic constitutive relation despite the asserted collinearity of ${\dot{\boldsymbol\epsilon}}$ and ${\boldsymbol\tau}$, since the viscosity depends on the orientation of the CPO relative to the stress. 
Notice that because $\langle D \rangle$ depends only on the second- and fourth-order orientation tensors, $\langle {\bf c}^2 \rangle$ and $\langle {\bf c}^4 \rangle$, it is limited how much information about $c$-axis clustering is needed to determine the effect of CPO on viscosity.  


In the case of glacier ice with a strongly-developed single maximum, the anisotropic strain-rate enhancements have been measured in lab tests of compression ($E_{\rm min}=E_{zz}$) and shear ($E_{\rm max}=E_{xz}$) along the preferred direction, suggesting $E_{\rm min}\simeq 0.1$ to $0.01$ and $E_{\rm max}\simeq 10$.

![](https://raw.githubusercontent.com/nicholasmr/specfab/main/images/tranisotropic/deck-of-cards/ice-cards-VA.png){: style="width:300px"}

# Anisotropic strain-rate enhancement

Given a bulk anisotropic rheology ${\dot{\boldsymbol\epsilon}}(\boldsymbol\tau)$, where ${\dot{\boldsymbol\epsilon}}$ and ${\boldsymbol\tau}$ are the 
bulk strain-rate and deviatoric stress tensors, respectively, 
the *directional strain-rate enhancement factors* $E_{ij}$ are defined as the $({\bf e}_i, {\bf e}_j)$-components of ${\dot{\boldsymbol\epsilon}}$ relative to that of the rheology in the limit of an isotropic CPO:

$$ 
E_{ij} = \frac{
{\bf e}_i \cdot {\dot{\boldsymbol\epsilon}}({\boldsymbol\tau}) \cdot {\bf e}_j 
}{
{\bf e}_i \cdot {\dot{\boldsymbol\epsilon}}_{\mathrm{iso}}({\boldsymbol\tau}) \cdot {\bf e}_j 
}
,
 \qquad(1)
$$

for a stress state aligned with $({\bf e}_i, {\bf e}_j)$:

$$
{\boldsymbol\tau}({\bf e}_i, {\bf e}_j) = \tau_0
\begin{cases}
    {\bf I}/3 - {\bf e}_i {\bf e}_i \;\quad\text{if}\quad i=j \\
    {\bf e}_i {\bf e}_j + {\bf e}_j {\bf e}_i \quad\text{if}\quad i\neq j \\
\end{cases}
.
$$

In this way:

* ${E_{11}}$ is the longitudinal strain-rate enhancement along ${\bf e}_{1}$ when subject to compression along ${\bf e}_{1}$,

* ${E_{12}}$ is the ${\bf e}_{1}$&mdash;${\bf e}_{2}$ shear strain-rate enhancement when subject to shear in the ${\bf e}_{1}$&mdash;${\bf e}_{2}$ plane,

* ...and so on.

To be clear, $E_{ij}>1$ implies the material response is *softened* due to fabric (compared to an isotropic CPO), whereas $E_{ij}<1$ implies *hardening*.

In practice, *specfab* tracks only the Voigt vector of $E_{ij}$ (since it is symmetric), defined as:

$$
E_i \equiv (E_{11},E_{22},E_{33},E_{23},E_{13},E_{12})
\qquad\text{for}\qquad i = 1,2,\cdots,6
.
$$

### Eigenenhancements

*Eigenenhancements* are defined as the enhancement factors with respect to the symmetry axes ${\bf m}_i$ of the CPO: 

$${\bf e}_i = {\bf m}_i .$$

These are the enhancements factors needed to specify the viscous anisotropy in [bulk rheologies](constitutive-viscoplastic.md):

| Transversely isotropic | Orthotropic |
| :-: | :-: |
| ![](https://raw.githubusercontent.com/nicholasmr/specfab/main/images/material-symmetries/icesym-traniso-viscous.png){: style="width:320px"} | ![](https://raw.githubusercontent.com/nicholasmr/specfab/main/images/material-symmetries/icesym-ortho-viscous.png){: style="width:340px"} |

### Homogenization 

Calculating $E_{ij}$ using (1) for a given CPO requires an *effective* rheology that takes the microstructure into account.

In the simplest case, polycrystals may be regarded as an ensemble of interactionless grains (monocrystals), subject to either a homogeneous stress field over the polycrystal scale:

$$
{\boldsymbol\tau}' = {\boldsymbol\tau}
,
\qquad\qquad \text{(Sachs's hypothesis)}
$$

or a homogeneous stain-rate field:

$$
{\dot{\boldsymbol\epsilon}}' = {\dot{\boldsymbol\epsilon}} 
,
\qquad\qquad \text{(Taylor's hypothesis)}
$$

where ${\boldsymbol\tau}'$ and ${\dot{\boldsymbol\epsilon}}'$ are the *microscopic* (grain-scale) stress and strain-rate tensors, respectively.

The effective rheology can then be approximated as the ensemble-averaged monocrystal rheology for either case:

$$
{\dot{\boldsymbol\epsilon}}^{\mathrm{Sachs}} = \langle {\dot{\boldsymbol\epsilon}}'({\boldsymbol\tau}') \rangle = \langle {\dot{\boldsymbol\epsilon}}'({\boldsymbol\tau}) \rangle
,
\qquad\qquad \text{(Sachs homogenization)}
$$

$$
\qquad
{\dot{\boldsymbol\epsilon}}^{\mathrm{Taylor}} = \langle {\boldsymbol\tau}'({\dot{\boldsymbol\epsilon}}') \rangle^{-1} = \langle {\boldsymbol\tau}'({\dot{\boldsymbol\epsilon}}) \rangle^{-1}
,
\qquad \text{(Taylor homogenization)}
$$

where $\langle \cdot \rangle^{-1}$ inverts the tensorial relationship.

If a linear combination of the two homogenizations is considered, equation (1) can be approximated as 

$$
E_{ij} = (1-\alpha) \frac{{\bf e}_i \cdot {\dot{\boldsymbol\epsilon}}^{\mathrm{Sachs}}({\boldsymbol\tau}) \cdot {\bf e}_j}
{{\bf e}_i \cdot {\dot{\boldsymbol\epsilon}}^{\mathrm{Sachs}}_{\mathrm{iso}}({\boldsymbol\tau}) \cdot {\bf e}_j }
+ {\alpha} \frac{ {\bf e}_i \cdot {\dot{\boldsymbol\epsilon}}^{\mathrm{Taylor}}({\boldsymbol\tau}) \cdot {\bf e}_j }
{ {\bf e}_i \cdot {\dot{\boldsymbol\epsilon}}^{\mathrm{Taylor}}_{\mathrm{iso}}({\boldsymbol\tau}) \cdot {\bf e}_j }
,
$$

or simply

$$
E_{ij} = (1-\alpha)E_{ij}^{\mathrm{Sachs}} + {\alpha}E_{ij}^{\mathrm{Taylor}} ,
$$

where $\alpha\in[0;1]$ is a free parameter.

!!! warning "Grain parameters"
    The grain viscous parameters used for homogenization should be understood as the *effective* values needed to reproduce deformation experiments on polycrystals; they are not the values derived from experiments on single crystals.

