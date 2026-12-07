# State space 

If concerned with the distribution of a *single* crystallographic axis, three types of idealized CPO states can be said to exist:

* **Pole CPO**: all axes are perfectly aligned, i.e. perfect single maximum (unidirectional).
* **Planar CPO**: all axes are perfectly distributed on a plane, i.e. a great circle on $S^2$.
* **Circle CPO**: all axes are perfectly distributed on a small circle on $S^2$.

Each of these can be expanded as a spherical harmonics series by using the sifting property of the delta function $\delta({\hat {\bf r}})$.

### Pole

Consider the case where slip-plane normals are perfectly aligned with ${\hat {\bf r}}_0$ such that $n({\hat {\bf r}}) = \delta({\hat {\bf r}}- {\hat {\bf r}}_0)$ where ${\hat {\bf r}}(\theta,\phi)$ is an arbitrary radial unit vector.
The corresponding expansion coefficients follow from the evaluating overlap integral 

$$
n_l^m 
= \int_{S^2} \delta(\hat{{\bf r}}-{\hat {\bf r}}_0) (Y_l^m(\hat{{\bf r}}))^* \,\mathrm{d}\Omega
= (Y_l^m({\hat {\bf r}}_0))^*
.
$$

### Planar and circle

Planar and circle distributions follow from averaging the delta function over a desired co-latitude $\theta$ &mdash; i.e., the co-latitude where $n(\hat{{\bf r}})$ should be sharply defined &mdash; in which case all zonal structure vanishes ($m\neq 0$ components vanish) and we are left with

$$
n_l^m(\theta) = 
\begin{cases}
Y_l^0(\theta, \phi=0) \qquad\text{if}\quad m=0\\
0 \qquad\qquad\qquad\quad \text{if} \quad m\neq 0
\end{cases}
.
$$

Here, ${\hat {\bf r}}_0$ is to be understood as the rotational symmetry axis of $n(\hat{{\bf r}})$, and the co-latitude is defined w.r.t. ${\hat {\bf r}}_0$, not $\hat{{\bf z}}$.

### Axisymmetric subspace 

The state space of axisymmetric CPOs can conveniently be represented in the truncated spherical harmonic subspace spanned by $m=0$ modes (no angular structure about $z$). 

In the below figure, the idealized distributions are shown in this subspace, where the white area represents the subspace of admissible CPOs when expressed in terms of the normalized coefficients of lowest order: $n_2^0/n_0^0$ and $n_4^0/n_0^0$.

The states of a perfect girdle (planar) and single-maximum (pole) CPO are denoted by brown and green dots in the upper left and right corner of the plot, respectively, and the bottom dashed line denotes a perfect circle fabric, depending on $\theta$.

![](snippets/representation/state-space-ideal.png){: style="width:500px;"}

#### 📝 Code example

The idealized distributions can be synthesized using *specfab* as follows

```python
--8<-- "docs/snippets/representation/ideal-states.py"
```

![](snippets/representation/ideal-states.png){: style="width:350px;"}

