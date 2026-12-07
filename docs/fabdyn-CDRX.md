# Continous dynamic recrystallization (CDRX) 

/// html | div[style='float: left; width: 25%; text-align: center;']
![](https://raw.githubusercontent.com/nicholasmr/specfab/main/images/tranisotropic/iceproc-CDRX.png){: style="width:120px"}
///
/// html | div[style='float: right; width: 75%;']
Polygonization (rotation recrystallization, CDRX) accounts for the division of grains along internal sub-grain boundaries resulting from local strain incompatibilities. 
In effect, CDRX reduces the average grain size upon grain division but does not necessarily change the CPO much ([Alley, 1992](https://doi.org/10.3189/S0022143000003658)). 
///
/// html | div[style='clear: both;']
///

Following [Gödert (2003)](https://doi.org/10.1007/s001610050095), CDRX can be modeled by approximating this effect as a Laplacian diffusive process on $S^2$:

$$
\frac{\mathrm{D} n}{\mathrm{D} t} = \Lambda\nabla^2 n  ,
$$

where $\Lambda$ is the CDRX rate-factor magnitude that depends on temperature, stress, strain-rate, etc. ([Richards et al., 2021](https://doi.org/10.1016/j.epsl.2020.116718)).

### Matrix model 

The corresponding effect on the continuous distribution function is 

$$
\frac{\mathrm{D} n}{\mathrm{D} t} = \Lambda\nabla^2 n 
\quad\Longrightarrow\quad
\frac{\mathrm{D} {\bf s}}{\mathrm{D} t} = {\bf M_{\mathrm{CDRX}}} \cdot {\bf s} .
$$

![](snippets/dynamics/fabric-evolution-CDRX.gif){: style="width:580px"}

### 📝 Code example 

```python
--8<-- "docs/snippets/dynamics/fabdyn-CDRX.py"
```

