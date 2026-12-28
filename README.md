# IMU and Leica Position Fusion on EuRoC with a Multiplicative EKF

## Motivation

### From Propulsive Landing to State Estimation

My primary motivation for understanding the theory and implementing my own Kalman Filter began summer 2026 when I wanted to eventually develop
a model rocket capable of propulsively landing itself. Given vast amount of online resources out there.
however I wanted a deeper understanding of GNC and being swift wouldve worked against me in this situation. Thus, I chose to read a graduate level paper: Quaternion Kinematics for the Error-State Kalman Filter by Joan Solá to learn Kalman Filtering from first principles
and test it on real-world flight data from ETH EuRoC MAV Dataset.

### Penn State SSPL and the Teensy 4.1 Port

Coincidently, although this project serves to one day be flown on my personal TVC, the Student Space Programs Laboratory (SSPL) organization at Penn State that I was a part of
had a payload project that needed a navigation system. So, currently I am in the process of making a flight capable variant of my MEKF on python into C that runs on a teensy 4.1
and uses GPS and baro sensors for measurement updates.

## Why I Chose the MEKF Variant

There are various filters I couldve chosen from, however, coming from a place where I had never worked with navigation math before, I wanted to hit a sweet spot: an algorithm that was mathematically rigorous enough to get me the necessary exposure into nonlinear state estimation, while also being doable in within semester without overwhelming myself.

Ultimately I was facing three choices: the Multiplicative Extended Kalman Filter (MEKF), the Unscented Kalman Filter (UKF), and the Invariant Extended Kalman Filter (InEKF). The UKF uses a set of sample points to estimate how uncertainty changes over time. The InEKF takes a more geometric approach that requires mathematics I had yet to study. However, the MEKF allowed me to explore quaternion mathematics and nonlinear state estimation at a manageable pace. Given these considerations, I felt the MEKF was the best filter for me to learn and implement from scratch within a semester.

### Learning Quaternion Kinematics from First Principles
My educational background at this point consisted of undergraduate differential equations, vector calculus, linear algebra, as well as physics. Initially the first couple pages were difficult to comprehend however the rate at which I gathered each line from the paper increased as I became familiar with the advanced notation over time. For example, it took me a month to decipher the first section of the paper and merely two week to decipher the second and third sections. 

I felt this was worth sharing as it is a strong indicator of my brain becoming more dynamic and familiar with GNC. I will inevitably carry this momentum into my readings of how guidance and control work with thrust vector control.

### Handwritten Derivations

I collected the derivations I used while building the filter in two sets of working notes.[^notes]

- [Kinematics and MEKF derivations](docs/Kinematics.pdf) (16 pages) — quaternion integration, error propagation, the Leica measurement model, and the covariance reset.
- [Statistics and uncertainty propagation](docs/Statistics.pdf) (8 pages) — IMU noise, covariance, and the NIS and NEES consistency checks.
- [Complete handwritten notebook](docs/Complete-Notebook.pdf) (68 pages, 44 MB) — the original scan with all derivations, worked examples, and study notes.

### Why a Four-Component Quaternion Has a Three-Component Attitude Error From First Principles
**My insights**

There are too many to list in the following sections, so I will only discuss the key insights that pertain to the MEKF.

**What is a quaternion? What motivated Hamilton to create them?**

Complex numbers already existed before Hamilton developed quaternion algebra. Multiplication by a unit complex number describes a rotation in two dimensions. Hamilton wanted to extend complex arithmetic to three dimensions.

He spent years working with a system of triples analogous to complex numbers.

```math
q = a + bi + cj \qquad \text{analogous to} \qquad z = a + bi
```

However, there was a glaring issue. If $i^2 = -1$ and $j^2 = -1$, what was $ij$? What was $ji$?

Hamilton's big breakthrough was to introduce a fourth component, $k$, and give up commutativity.

```math
i^2 = j^2 = k^2 = ijk = -1 \qquad \text{(Hamilton)}
```

It is also worth recognizing the JPL convention.

```math
i^2 = j^2 = k^2 = -1, \qquad ijk = +1 \qquad \text{(JPL)}
```

Now there was a definition for $ij$ and $ji$, namely $k$ and $-k$ respectively under Hamilton, with the signs reversed under JPL. In this project I use Hamilton multiplication and define my attitude quaternion to rotate vectors from the local frame into the global frame.

---

**The Cayley–Dickson construction**

```math
A = a + bi, \qquad C = c + di
```

```math
Q = A + Cj = (a + bi) + (c + di)j = a + bi + cj + dk, \qquad k = ij
```

Relabeling the components gives us the quaternion!

```math
q = q_w + q_x i + q_y j + q_z k
```

I write it as a four-component column vector with the scalar first.

```math
q = \begin{bmatrix} q_w \\ q_x \\ q_y \\ q_z \end{bmatrix}
= \begin{bmatrix} q_w \\ \mathbf{q}_v \end{bmatrix}
```

At first this appears counterintuitive. How do four components describe a 3D rotation?

When working with rotations, we only deal with the unit case.

```math
\lVert q\rVert^2 = q_w^2 + q_x^2 + q_y^2 + q_z^2 = 1, \qquad q \in S^3
```

This constraint leaves three independent degrees of freedom. The MEKF keeps the four-component quaternion for attitude and describes a small change in attitude with a three-component rotation vector.

For a rotation through angle $\phi$ about a unit axis $\mathbf{u} = (u_x,u_y,u_z)^\top$, let $u = u_x i + u_y j + u_z k$ be the corresponding pure quaternion.

```math
q = \exp\left(\frac{\phi}{2}u\right)
= \cos\left(\frac{\phi}{2}\right) + u\sin\left(\frac{\phi}{2}\right)
```

```math
\begin{aligned}
q_w &= \cos(\phi/2) && \text{(scalar part)} \\
q_x &= u_x\sin(\phi/2) \\
q_y &= u_y\sin(\phi/2) && \text{(vector components } q_x,q_y,q_z\text{)} \\
q_z &= u_z\sin(\phi/2)
\end{aligned}
```

**A note on composition**

Quaternion multiplication is generally noncommutative. For rotations, I use $\mathrm{Exp}(\boldsymbol{\theta})$ to denote the rotation matrix associated with a rotation vector $\boldsymbol{\theta}$. In general,

```math
\mathrm{Exp}(\boldsymbol{\theta}_1 + \boldsymbol{\theta}_2)
\ne \mathrm{Exp}(\boldsymbol{\theta}_1)\mathrm{Exp}(\boldsymbol{\theta}_2).
```

Here we introduce the right Jacobian of $SO(3)$, denoted by $J_r$. For a small change $\delta\boldsymbol{\theta}$, the following approximation holds to first order.

```math
\mathrm{Exp}(\boldsymbol{\theta}+\delta\boldsymbol{\theta})
\approx \mathrm{Exp}(\boldsymbol{\theta})
\mathrm{Exp}\left(J_r(\boldsymbol{\theta})\,\delta\boldsymbol{\theta}\right)
```

But first, let us analyze quaternion composition closely. At first glance, the algebra looks tedious.

```math
(a + bi + cj + dk) \otimes (e + fi + gj + hk)
```

However, we can use scalar and vector parts to simplify the computation.

```math
q \otimes p =
\begin{bmatrix}
q_w p_w - \mathbf{q}_v^\top \mathbf{p}_v \\
q_w \mathbf{p}_v + p_w \mathbf{q}_v + \mathbf{q}_v \times \mathbf{p}_v
\end{bmatrix}
```

We can see where the noncommutativity comes from. When we reverse the order, only the cross product changes sign.

This form makes it easy to represent quaternion composition as matrix multiplication. We introduce left and right multiplication matrices.

```math
[q]_L p = [p]_R q = q \otimes p, \qquad
[q]_R p = [p]_L q = p \otimes q
```

We also introduce the skew operator.

```math
[\mathbf{v}_1]_\times \mathbf{v}_2
= -[\mathbf{v}_2]_\times \mathbf{v}_1
= \mathbf{v}_1 \times \mathbf{v}_2
= -\mathbf{v}_2 \times \mathbf{v}_1
```

**(1) Quaternions as 3D rotations**

Represent $\mathbf{x}$ as a pure quaternion with zero scalar part. For a unit quaternion $q$, its conjugate $q^*$ is also its inverse.

```math
\begin{bmatrix}0\\\mathbf{x}'\end{bmatrix}
= q \otimes \begin{bmatrix}0\\\mathbf{x}\end{bmatrix} \otimes q^*
```

The two multiplications together rotate the component perpendicular to the axis through $\phi$, twice the half-angle in $q$.

**(2) Small-angle approximation**

For $\delta\boldsymbol{\theta}=\phi\mathbf{u}$ with $|\phi|\ll 1$ radian, we keep the first-order terms of sine and cosine.

```math
\delta q =
\begin{bmatrix}
1 \\
\frac{1}{2}\delta\boldsymbol{\theta}
\end{bmatrix}
+ O\left(\lVert\delta\boldsymbol{\theta}\rVert^2\right)
```

This is where the three-component attitude error enters my filter. I apply the correction on the right as $q^+ = q \otimes \delta q$ and normalize the result.

**(3) Rodrigues' formula in quaternion form**

The full derivation is in my notes. For simplicity, I will just state the formula.

```math
R = (q_w^2 - \mathbf{q}_v^\top\mathbf{q}_v)I_3
+ 2q_w[\mathbf{q}_v]_\times
+ 2\mathbf{q}_v\mathbf{q}_v^\top
```

Here $\mathbf{x}' = R\mathbf{x}$ is the matrix equivalent of (1).

**(4) Rodrigues' rotation formula in axis-angle form**

Substituting $q_w = \cos(\phi/2)$ and $\mathbf{q}_v = \mathbf{u}\sin(\phi/2)$ into (3) gives the rotation through angle $\phi$ about the unit axis $\mathbf{u}$.

```math
R = I_3 + \sin\phi\,[\mathbf{u}]_\times
+ (1-\cos\phi)[\mathbf{u}]_\times^2
```

Using these core principles and expressions, we can construct the MEKF.

## Filter Design

Once the underlying principles of quaternions and their matrix analogs are known, the MEKF itself becomes a trivial application of these concepts.

### Reference Frames and the Right-Multiplicative Error Convention

Essentially, due to the high frequency of our IMU, we can take advantage of small angles (linearization) when propagating our nominal state and error state.

since our IMU is situated inside the drone, we can assume that the IMU might be placed slightly crooked (local frame) relative to the ground (global frame) and we can say that the local (l) -> global (g) transformation can be computed with an initial matrix R_GL where Solà denotes "GL" as l -> g and "LG" as g -> l

xG = R_GL xL

But what is x?

fundamentally:
δx has six components: δp, δv, δθ, δab, δωb, δg 
u (noise) and w (bias change) otherwise have four components together, which are largely unknown, but can be written as a covariance matrix

the full equation becomes: δx dot = Aδx + Bu~ + Ww

(quick rundown of each jacbobian)
A = exp ...


we isolate it in terms of noise and the error state propogation:

The Covariance Matrices:
P = 1/N Σ δx δxᵀ where N-1 is the rank of the matrix
Q = [U W]

The kinematic equations:
δp ← δp + δv ∆t (207a)
δv ← δv + (−R[am−ab]× δθ −Rδab + δg)∆t + vi (207b)
δθ← R⊤{(ωm−ωb)∆t}δθ −δωb∆t + θi (207c)
δab ← δab + ai (207d)
δωb ← δωb + ωi (207e)
δg ← δg (207f)

where vi, θi, ai and ωi are the random impulses.

Vi = 
Θi = 
Ai = 
Ωi = 

The error-state Jacobian and perturbation matrices:

The full form of the matrix can be found in my notes but for now I will simply write the ESKF prediction equations:
<δx> ← F_x(x,um) <δx>
P ← F_x P F_x⊤ + F_i Qi F_i⊤

where F_i is built from the kinematic equations.

Time Integration of Rotation Rates:
essentially we aim to propagate q_n+1 and R_n+1, reasoned from first principles:

from (2) we know the small angle approximation of a rotation quaternion, however our IMU gives us readings in rad * s^-1
thus we take the derivative of the small angle quaternion qL with respect to t to get a pure quaternion with its vector component
as omega.

ωL = 
[   0   ]
[1/2 * ω]

we define the derivative of a quaternion as q dot = q ⊗ ωL

from that we get q_n+1 = (fill this out)

we get the 1st order integrator:
(fill this out)


### Stationary Calibration and Initial Covariance

### How Ground Truth Enters the Initial Attitude Estimate

### IMU and Leica Timestamp Alignment

## IMU Propagation

### Position, Velocity, and Quaternion Integration

### Error Dynamics and Discrete Process Noise

## Leica Position Updates

### From IMU Position to Prism Position

### Measurement Jacobian and Kalman Gain

### Error Injection and Covariance Reset

## Results and Consistency Checks

### What Went Wrong in the First Run?

### Predicted Uncertainty vs. Observed Innovations

### Normalized Innovation Squared (NIS)

## Limitations and Next Steps

### Separating Timing Errors from Measurement Noise

### Planned Validation Against EuRoC Ground Truth

### Planned Monte Carlo Validation

## References

[^notes]: The bookmarks use my original notebook page numbers. On page 58, the opening line should read $E[s^2] = \sigma^2$, as shown in the final line.
