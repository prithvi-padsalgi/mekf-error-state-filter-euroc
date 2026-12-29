# IMU and Leica Position Fusion on EuRoC with a Multiplicative EKF

## Motivation

### From Propulsive Landing to State Estimation

In the summer of 2026, I started looking into how I could build a model rocket capable of landing itself propulsively. Given the resources available online, I could've moved fairly quickly, but I wanted to understand the guidance, navigation and control (GNC) theory behind it. I started with navigation by working through Joan Solà's *Quaternion Kinematics for the Error-State Kalman Filter* and testing my implementation on flight data from the EuRoC MAV dataset.

### Penn State SSPL and the Teensy 4.1 Port

Coincidentally, a payload project at Penn State's Student Space Programs Laboratory (SSPL), which I was part of, needed a navigation system. I originally had my own thrust vector control (TVC) project in mind, but I'm now porting my Python MEKF to C for the payload. The plan is to run it on a Teensy 4.1 and use GPS and barometer readings for measurement updates.

## Why I Chose the MEKF Variant

I'd never worked with the math behind navigation before, so I wanted to hit a sweet spot. I wanted a rigorous introduction to nonlinear state estimation and a filter I could reasonably implement from scratch in a semester.

The three filters I looked at were the Multiplicative Extended Kalman Filter (MEKF), the Unscented Kalman Filter (UKF), and the Invariant Extended Kalman Filter (InEKF). The UKF propagates a set of sample points to estimate how the mean and covariance change. The InEKF defines the error using symmetries of the system, which involved math I had yet to study. I settled on the MEKF because I could work through the quaternion kinematics and see how they fit into the filter, from prediction to correction.

### Learning Quaternion Kinematics from First Principles
At this point I'd taken undergraduate differential equations, vector calculus, linear algebra and physics. It took me a month to decipher the first section of the paper. Once I got used to the notation, I worked through the second and third sections in just two weeks.

I felt that was worth sharing because of how much time I spent on those first few pages. I'm hoping that familiarity with rotation math carries over as I start reading about guidance and control for my TVC project.

### Handwritten Derivations

I collected the derivations I used while building the filter in two sets of working notes.[^notes]

- [Kinematics and MEKF derivations](docs/Kinematics.pdf) (16 pages) — quaternion integration, error propagation, the Leica measurement model, and the covariance reset.
- [Statistics and uncertainty propagation](docs/Statistics.pdf) (8 pages) — IMU noise, covariance, and the NIS and NEES consistency checks.
- [Complete handwritten notebook](docs/Complete-Notebook.pdf) (68 pages, 44 MB) — the original scan with all derivations, worked examples, and study notes.

### Why a Four-Component Quaternion Has a Three-Component Attitude Error
**My insights**

I'll focus on the parts of the derivation that I ended up using in my MEKF.

**What is a quaternion? What problem was Hamilton trying to solve?**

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

To see why order matters, I'll start with the full quaternion product.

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

Now that I can describe the same rotation with a quaternion or a matrix, I can use both to explain how I propagate and correct the attitude estimate.

### Reference Frames and the Right-Multiplicative Error Convention

Say I mount the IMU slightly crooked inside the drone. Even if the drone is perfectly level, the IMU's idea of "up" in its own coordinates is going to look a little different from mine on the ground.

I'll call the IMU frame local ($L$) and the ground frame global ($G$). Following Solà's notation, I read the subscripts from right to left. If I take the same vector and express it in both frames, I get

```math
\mathbf{x}_G = R_{GL}\mathbf{x}_L, \qquad R_{LG} = R_{GL}^{\top}.
```

Now suppose my estimate of $R_{GL}$ is slightly off. Which side do I multiply the correction on?

I chose to express the attitude error in the local frame. So the small rotation acts on $\mathbf{x}_L$ first, before I rotate it into the global frame. This is where the "right" in right-multiplicative comes from.

```math
R_{\mathrm{true}} = R_{GL}\,\mathrm{Exp}(\delta\boldsymbol{\theta}),
\qquad q_{\mathrm{true}} = q_{GL}\otimes\delta q.
```

The IMU samples at 200 Hz, so I get a reading roughly every 5 ms. 

**But what is $\mathbf{x}$?**

Up until now I've used $\mathbf{x}$ for an arbitrary vector. From here on, it's the state I'm trying to estimate. Directly underneath it I've written the corresponding error in each quantity.

```math
\begin{aligned}
\mathbf{x} &= (\mathbf{p},\ \mathbf{v},\ q,\ \mathbf{a}_b,\ \boldsymbol{\omega}_b,\ \mathbf{g}) \\
\delta\mathbf{x} &= (\delta\mathbf{p},\ \delta\mathbf{v},\ \delta\boldsymbol{\theta},\ \delta\mathbf{a}_b,\ \delta\boldsymbol{\omega}_b,\ \delta\mathbf{g}).
\end{aligned}
```

That's position, velocity, attitude, accelerometer bias, gyro bias and gravity. Counting the four entries in $q$ gives me 19 numbers. Counting the three entries in $\delta\boldsymbol{\theta}$ gives me 18. I kept Solà's gravity terms in the derivation, although in [my implementation](propogation.py) I fix gravity at $(0,0,-9.81)\ \mathrm{m/s^2}$ and initialize its uncertainty to zero.

**Continuous-time error dynamics**

I write the continuous-time error dynamics as

```math
\delta\dot{\mathbf x}=f(t,\delta\mathbf x,\tilde{\mathbf u},\mathbf w),
\qquad f(t,\mathbf 0,\mathbf 0,\mathbf 0)=\mathbf 0.
```

Here $\tilde{\mathbf u}$ contains the accelerometer and gyroscope measurement noise, and $\mathbf w$ drives the two bias random walks. Evaluating the Jacobians along the nominal trajectory at zero error and zero noise gives

```math
A=\left.\frac{\partial f}{\partial\delta\mathbf x}\right|_0,\qquad
B=\left.\frac{\partial f}{\partial\tilde{\mathbf u}}\right|_0,\qquad
W=\left.\frac{\partial f}{\partial\mathbf w}\right|_0.
```

To first order,

```math
\delta\dot{\mathbf x}=A\,\delta\mathbf x+B\,\tilde{\mathbf u}+W\,\mathbf w.
```

I define each additive error as the true value minus my estimate and express the attitude error in the IMU frame. With $R$ mapping IMU coordinates to global coordinates, I use

```math
R=R_{GL},\qquad R_{\mathrm{true}}=R\,\mathrm{Exp}(\delta\boldsymbol\theta),\qquad
\mathbf a=\mathbf a_m-\mathbf a_b,\qquad
\boldsymbol\omega=\boldsymbol\omega_m-\boldsymbol\omega_b.
```

I use the same order for the rows and columns of $A$ as I did for $\delta\mathbf x$. Each row of blocks gives the rate of change of one error. Each column identifies the error I'm differentiating with respect to.

```math
A_{ij}=\left.\frac{\partial f_i}{\partial(\delta\mathbf x)_j}\right|_0,\qquad
A=
\begin{bmatrix}
0&I_3&0&0&0&0\\
0&0&-R[\mathbf a]_\times&-R&0&I_3\\
0&0&-[\boldsymbol\omega]_\times&0&-I_3&0\\
0&0&0&0&0&0\\
0&0&0&0&0&0\\
0&0&0&0&0&0
\end{bmatrix}\in\mathbb R^{18\times18}.
```

**The state transition matrix**

$A$ tells me how fast the errors are changing. To find the errors at the next IMU reading, I integrate over $\Delta t$. If I hold $A$ constant and leave out the noise, I get

```math
\delta\mathbf x_{n+1}=F_x\,\delta\mathbf x_n,\qquad
F_x=e^{A\Delta t}=I_{18}+A\Delta t+\frac{A^2\Delta t^2}{2!}+\cdots.
```

The exponential applies to the whole matrix. To get $A^2$, I multiply $A$ by itself using matrix multiplication.

If I keep just the first two terms, I multiply every block of $A$ by $\Delta t$ and add the $3\times3$ identity to each diagonal block. Everything off the diagonal stays as it was in $A\Delta t$.

```math
F_x\approx I_{18}+A\Delta t=
\begin{bmatrix}
I_3 & I_3\Delta t & 0 & 0 & 0 & 0 \\
0 & I_3 & -R[\mathbf a]_\times\Delta t & -R\Delta t & 0 & I_3\Delta t \\
0 & 0 & I_3-[\boldsymbol\omega]_\times\Delta t & 0 & -I_3\Delta t & 0 \\
0 & 0 & 0 & I_3 & 0 & 0 \\
0 & 0 & 0 & 0 & I_3 & 0 \\
0 & 0 & 0 & 0 & 0 & I_3
\end{bmatrix}.
```

I'll keep the full exponential for the third diagonal block. Since all the blocks below the diagonal of $A$ are zero, the third diagonal block of $A^k$ is simply the third diagonal block of $A$ raised to the power $k$. So the terms I left out of that block are easy to write down.

```math
\begin{aligned}
(F_x)_{\theta\theta}
&=I_3-[\boldsymbol\omega]_\times\Delta t
+\frac{[\boldsymbol\omega]_\times^2\Delta t^2}{2!}-\cdots\\
&=\exp(-[\boldsymbol\omega]_\times\Delta t)=\Delta R^\top.
\end{aligned}
```

Here $\Delta R=\exp([\boldsymbol\omega]_\times\Delta t)$ is the rotation from Rodrigues' formula (4). The transpose appears because changing the sign of the angle gives the inverse rotation.

**The kinematic equations**

In Solà's equations (207a–f), I replace the third diagonal block above with $\Delta R^\top$ and leave the other blocks unchanged. I then add the noise accumulated over the interval. The errors on the right are evaluated at the start of the step.

```math
\begin{aligned}
\delta\mathbf{p} &\leftarrow \delta\mathbf{p}+\delta\mathbf{v}\Delta t \\
\delta\mathbf{v} &\leftarrow \delta\mathbf{v}+(-R[\mathbf{a}]_\times\delta\boldsymbol{\theta}-R\delta\mathbf{a}_b+\delta\mathbf{g})\Delta t+\mathbf{v}_i \\
\delta\boldsymbol{\theta} &\leftarrow \Delta R^\top\delta\boldsymbol{\theta}-\delta\boldsymbol{\omega}_b\Delta t+\boldsymbol{\theta}_i \\
\delta\mathbf{a}_b &\leftarrow \delta\mathbf{a}_b+\mathbf{a}_i \\
\delta\boldsymbol{\omega}_b &\leftarrow \delta\boldsymbol{\omega}_b+\boldsymbol{\omega}_i \\
\delta\mathbf{g} &\leftarrow \delta\mathbf{g}.
\end{aligned}
```

Collecting the coefficients of the six errors in (207a–f) gives me the discrete state transition matrix for this approximation.

```math
F_x =
\begin{bmatrix}
I_3 & I_3\Delta t & 0 & 0 & 0 & 0 \\
0 & I_3 & -R[\mathbf a]_\times\Delta t & -R\Delta t & 0 & I_3\Delta t \\
0 & 0 & \Delta R^\top & 0 & -I_3\Delta t & 0 \\
0 & 0 & 0 & I_3 & 0 & 0 \\
0 & 0 & 0 & 0 & I_3 & 0 \\
0 & 0 & 0 & 0 & 0 & I_3
\end{bmatrix}
\in\mathbb R^{18\times18}.
```

**Where I use the right Jacobian**

In [my code](propogation.py), I use the average of the two bias-corrected gyro readings to evaluate the right Jacobian. I'll call the rotation vector I get from that average $`\boldsymbol{\theta}_1`$ and the small change due to gyro bias error and noise $`\boldsymbol{\theta}_2`$.

```math
\boldsymbol{\theta}_1=\frac{\boldsymbol{\omega}_n+\boldsymbol{\omega}_{n+1}}{2}\Delta t,
\qquad
\boldsymbol{\theta}_2=-\delta\boldsymbol{\omega}_b\Delta t+\boldsymbol{\theta}_i.
```

Both terms enter the same rotation vector. To write the change as a separate rotation on the right, I use the composition rule from earlier. To first order in $`\boldsymbol{\theta}_2`$,

```math
\mathrm{Exp}(\boldsymbol{\theta}_1+\boldsymbol{\theta}_2)
\approx
\mathrm{Exp}(\boldsymbol{\theta}_1)\,
\mathrm{Exp}\!\left(J_r(\boldsymbol{\theta}_1)\boldsymbol{\theta}_2\right).
```

The second exponential gives me the small rotation to apply after the nominal rotation. Substituting for $`\boldsymbol{\theta}_2`$ and writing $`J_r=J_r(\boldsymbol{\theta}_1)`$, I get

```math
\delta\boldsymbol{\theta}_{n+1}
\approx
\Delta R^\top\delta\boldsymbol{\theta}_n
-J_r\,\delta\boldsymbol{\omega}_b\Delta t
+J_r\,\boldsymbol{\theta}_i.
```

The transpose expresses the error I already had in the new IMU frame. $`J_r`$ acts on the error introduced during this step. That's why I replace $`-I_3\Delta t`$ with $`-J_r\Delta t`$ in block row 3, column 5 of $`F_x`$, and put $`J_r`$ in block row 3, column 2 of $`F_i`$ for the gyro noise. Taking $`J_r\approx I_3`$ gives me (207c) again.

**The covariance matrices**

I don't know what the four random impulses $\mathbf{v}_i,\boldsymbol{\theta}_i,\mathbf{a}_i,\boldsymbol{\omega}_i$ were over those 5 ms. What I do have are the noise densities and bias random walks in [EuRoC's IMU file](imu0/sensor.yaml).

I use $P$ for the covariance of the error state and $Q_i$ for the covariance of the four impulses over one time step. I assume the four noise sources are mutually independent. Within each source, the three axes are uncorrelated and have equal variance. I use per-sample standard deviations for accelerometer and gyro noise and continuous-time random walk coefficients for the two biases.

```math
\begin{aligned}
V_i &= \sigma_{a_n}^2\Delta t^2\,I_3, & \Theta_i &= \sigma_{\omega_n}^2\Delta t^2\,I_3, \\
A_i &= \sigma_{a_w}^2\Delta t\,I_3, & \Omega_i &= \sigma_{\omega_w}^2\Delta t\,I_3.
\end{aligned}
```

```math
Q_i=
\begin{bmatrix}
V_i & 0 & 0 & 0\\
0 & \Theta_i & 0 & 0\\
0 & 0 & A_i & 0\\
0 & 0 & 0 & \Omega_i
\end{bmatrix}
\in\mathbb R^{12\times12}.
```

I use Bessel's correction (dividing by $N-1$) when estimating sample variances from the stationary calibration data.

**The error-state Jacobian and perturbation matrices**

I left the full matrices in [my notes](docs/Kinematics.pdf). To build $F_x$, I read off the coefficients of the six errors above. To build $F_i$, I do the same for the four impulses. That gives me an $18\times18$ matrix and an $18\times12$ matrix, respectively.

Using the same column order as $Q_i$, I write the perturbation matrix in [my implementation](propogation.py) as

```math
F_i=
\begin{bmatrix}
0 & 0 & 0 & 0\\
I_3 & 0 & 0 & 0\\
0 & J_r & 0 & 0\\
0 & 0 & I_3 & 0\\
0 & 0 & 0 & I_3\\
0 & 0 & 0 & 0
\end{bmatrix}
\in\mathbb R^{18\times12}.
```

Accelerometer noise in the IMU frame enters the global velocity error through $-R$. I use $I_3$ in the second block row of $F_i$ because the accelerometer noise covariance is spherical.

```math
(-R)V_i(-R)^\top
=\sigma_{a_n}^2\Delta t^2\,RR^\top
=\sigma_{a_n}^2\Delta t^2\,I_3
=V_i.
```

Since the accelerometer noise has zero cross-covariance with the other three impulses, this substitution leaves the entire product $F_i Q_i F_i^\top$ unchanged. The equivalence holds for covariance propagation. To transform an individual noise sample, I still need $-R$.

Putting everything together, I get Solà's prediction equations (214–215).

```math
\begin{aligned}
\widehat{\delta\mathbf{x}} &\leftarrow F_x\widehat{\delta\mathbf{x}} \\
P &\leftarrow F_x P F_x^\top+F_i Q_i F_i^\top.
\end{aligned}
```

One thing I find interesting here is that I can skip the first line in my code. Once I apply a correction and reset the estimated error to zero, multiplying it by $F_x$ gives me zero again. But I still have uncertainty in that correction, and the next IMU reading introduces more. That's why I keep propagating $P$.

**Time integration of rotation rates**

Going back to (2), I have a quaternion written in terms of an angle, but my gyro gives me radians per second. How do I get from $q_n$ to $q_{n+1}$?

Over a very short interval $h$, the local rotation vector is approximately $\boldsymbol{\omega}_L h$. Substituting into (2) and multiplying on the right gives

```math
q(t+h) \approx q(t)\otimes
\begin{bmatrix}1 \\ \tfrac12\boldsymbol{\omega}_L h\end{bmatrix}.
```

Subtracting $q(t)$, dividing by $h$ and taking the limit gives me

```math
\dot q(t)=\lim_{h\to0}\frac{q(t+h)-q(t)}{h}
=\frac12 q(t)\otimes\begin{bmatrix}0 \\ \boldsymbol{\omega}_L\end{bmatrix}.
```

This gives me the instantaneous rate of change of the quaternion (Solà, §1.8, Eq. 144). To get the attitude at the next gyro sample, I expand $q(t_n+\Delta t)$ about $t_n$ as in (145).

```math
q_{n+1}=q_n+\dot q_n\Delta t
+\frac{1}{2!}\ddot q_n\Delta t^2
+\frac{1}{3!}q_n^{(3)}\Delta t^3
+\frac{1}{4!}q_n^{(4)}\Delta t^4+\cdots
```

**Where does angular acceleration enter?**

Let $\Omega$ be the pure quaternion formed from the local gyro rate. Its derivative contains the angular acceleration.

```math
\Omega=\begin{bmatrix}0 \\ \boldsymbol{\omega}_L\end{bmatrix},
\qquad
\dot\Omega=\begin{bmatrix}0 \\ \boldsymbol{\alpha}_L\end{bmatrix},
\qquad \boldsymbol{\alpha}_L=\dot{\boldsymbol{\omega}}_L.
```

Differentiating (144) once more, I have to apply the product rule since both the attitude and the angular rate can change between samples.

```math
\begin{aligned}
\ddot q
&=\frac12\dot q\otimes\Omega+\frac12 q\otimes\dot\Omega \\
&=\frac14 q\otimes\Omega\otimes\Omega+\frac12 q\otimes\dot\Omega.
\end{aligned}
```

Substituting back into the Taylor series and keeping terms through second order gives

```math
q_{n+1}=q_n\otimes\left(
1+\frac{\Delta t}{2}\Omega_n
+\frac{\Delta t^2}{8}\Omega_n\otimes\Omega_n
+\frac{\Delta t^2}{4}\dot\Omega_n
\right)+O(\Delta t^3).
```

The last term inside the parentheses is the first contribution from angular acceleration. It can be nonzero even if the spin axis stays fixed.

For constant angular velocity, I can write the quaternion increment as an exponential.

```math
\Delta q=\exp\left(\frac{\Omega_n\Delta t}{2}\right)
=\cos(\phi/2)+U\sin(\phi/2)
=\begin{bmatrix}\cos(\phi/2) \\ \mathbf{u}\sin(\phi/2)\end{bmatrix}.
```

Using (3) and (4), the same increment in matrix form is

```math
\Delta R=\exp([\boldsymbol{\omega}_n]_\times\Delta t)
=I_3+\sin\phi\,[\mathbf{u}]_\times+(1-\cos\phi)[\mathbf{u}]_\times^2.
```

That's the connection to [my implementation](propogation.py). I convert the incremental quaternion `qL` to `RL` using (3), then put `RL.T` in the $3\times3$ attitude block of `F_x`. For zero angular rate, both increments reduce to the identity.

**Using two gyro samples**

In practice I have two bias-corrected gyro readings, one at each end of the interval. I average the two readings,

```math
\bar{\boldsymbol{\omega}}=\frac{\boldsymbol{\omega}_n+\boldsymbol{\omega}_{n+1}}{2},
```

then use that rate in the quaternion exponential to get $q_{\mathrm{mid}}$. If angular velocity varies linearly, the average already includes the angular acceleration term from the Taylor series.

```math
\frac{\Delta t}{2}\bar\Omega
=\frac{\Delta t}{2}\left(\Omega_n+\frac{\Delta t}{2}\dot\Omega_n\right)
=\frac{\Delta t}{2}\Omega_n+\frac{\Delta t^2}{4}\dot\Omega_n.
```

**Non-coaxial spin and angular acceleration**

If I reverse the order of the two gyro readings, I get the same average angular velocity. For non-coaxial spin, however, reversing the order reverses the sign of the cross product. The midpoint increment alone misses this distinction.

In Solà's equation (159), subtracting the two pure quaternion products cancels their scalar parts and doubles the cross product. This changes the coefficient from $1/48$ to $1/24$ and gives the first-order integrator I use in [propogation.py](propogation.py).

```math
q_{n+1}\approx q_n\otimes\left(
q_{\mathrm{mid}}+\frac{\Delta t^2}{24}
\begin{bmatrix}0 \\ \boldsymbol{\omega}_n\times\boldsymbol{\omega}_{n+1}\end{bmatrix}
\right).
```

Under the same linear rate assumption, I can write the angular acceleration in terms of the two gyro readings.

```math
\boldsymbol{\alpha}=\frac{\boldsymbol{\omega}_{n+1}-\boldsymbol{\omega}_n}{\Delta t}.
```

Substituting into the vector part of the correction gives

```math
\begin{aligned}
\frac{\Delta t^2}{24}(\boldsymbol{\omega}_n\times\boldsymbol{\omega}_{n+1})
&=\frac{\Delta t^2}{24}\boldsymbol{\omega}_n\times
(\boldsymbol{\omega}_n+\boldsymbol{\alpha}\Delta t)\\
&=\frac{\Delta t^3}{24}(\boldsymbol{\omega}_n\times\boldsymbol{\alpha}).
\end{aligned}
```

Only the component of angular acceleration perpendicular to $`\boldsymbol{\omega}_n`$ contributes to this correction. For coaxial spin, angular acceleration can change the spin rate while the correction remains zero. The average rate already accounts for that change. I normalize the updated quaternion and use (3) to get $`R_{n+1}`$.

### Stationary Calibration and Initial Covariance

Now that we know how to propagate uncertainty using the covariance matrix and Jacobians, we need to estimate the initial state and decide how much confidence to place in it.

Even with the IMU sitting still, a small initial tilt error projects part of gravity onto the horizontal plane. Without measurement corrections, the resulting position error grows quadratically with time. An uncompensated gyro bias that causes tilt to accumulate can make the position error grow cubically. As long as the tilt stays small, doubling the time between corrections means roughly four times the drift from an initial tilt error and eight times the drift from that gyro bias.

For a stationary IMU with small tilt errors and no measurement corrections, each error source acting alone gives the following position drift.

| Initial error | Position error growth | Factor when elapsed time doubles |
|---|---|---:|
| Position | Constant, O(1) | 1× |
| Velocity | Linear, O(t) | 2× |
| Constant accelerometer bias | Quadratic, O(t²) | 4× |
| Roll or pitch error | Quadratic, O(t²) | 4× |
| Constant gyroscope bias affecting tilt | Cubic, O(t³) | 8× |

If I underestimate the initial uncertainty in $P_0$, the filter can give too little weight to the first Leica measurements and take longer to correct the initial error.

**Why can I average the gyro readings to get the bias?**

I used the stationary portion of the EuRoC recording from 22 to 31 seconds. At 200 Hz, that gives me 1,800 readings. For the gyro, I can write

```math
\boldsymbol{\omega}_m=\boldsymbol{\omega}+\boldsymbol{\omega}_b+\boldsymbol{\omega}_n.
```

With the drone sitting still, I take the true angular rate to be zero. Assuming the bias stays roughly constant over those nine seconds, the average reading gives me an estimate of the bias. Averaging reduces the contribution of independent, zero-mean noise to the variance of that estimate by a factor of 1,800.

I can estimate the spread of the readings around their mean from this window. Estimating how the bias itself wanders takes a longer recording. For that I use the random walk values in [EuRoC's IMU calibration file](imu0/sensor.yaml). In this model the standard deviation of a bias change grows with the square root of elapsed time.

**Why can't I do the same thing with the accelerometer?**

Even with the drone sitting on my desk, the accelerometer reads roughly one g. The desk supports the drone, so the ideal reading points opposite gravity. I normalize the average reading to get my estimate of the local vertical, `local_z`.

Suppose I measure $0.1962\ \mathrm{m/s^2}$ along an axis I thought was horizontal. Is the IMU tilted by about $1.15^\circ$, or is it level with a bias on that axis? From one stationary orientation, I can't separate the two. I initialize the accelerometer bias estimate to zero and account for the uncertainty in that assumption.

**How does an acceleration error become a tilt uncertainty?**

![A perpendicular acceleration error moves the tip of the ideal reading from A to B or C. The resulting signed tilt errors form a distribution around zero under a symmetric, zero-mean model.](docs/tilt-error.png)

The right angle in the sketch is between the ideal reading and the perpendicular acceleration error. The angle I'm interested in is down at the base, between the ideal reading and the measured one. In the plane of the sketch, let $\epsilon$ be the signed perpendicular error. For small errors,

```math
\delta\theta=\arctan\left(\frac{\epsilon}{g}\right)
\approx\frac{\epsilon}{g}.
```

The step I was missing was taking the variance of both sides.

```math
\mathrm{Var}(\delta\theta)\approx\frac{\mathrm{Var}(\epsilon)}{g^2},
\qquad
\sigma_{\mathrm{tilt}}\approx\frac{\sigma_\epsilon}{g}.
```

Zero on the graph means I estimated the tilt correctly. The drone could be tilted 30° and still have zero tilt error. I center the distribution at zero because I model the signed error as symmetric about zero. A fixed bias can still push the estimate to one side throughout a particular run.

In [propogation.py](propogation.py), I assume the same bias repeatability on each axis (0.020 g) and add the variance from bias random walk over the calibration window. This gives me the diagonal entries of `S_tilt`.

```math
\sigma_{\mathrm{tilt}}
=\frac{\sqrt{\sigma_{b_a}^2+Q_{aw}^2 T_{\mathrm{cal}}}}{g}
\approx 0.020\ \mathrm{rad}\approx 1.15^\circ.
```

That's a standard deviation for each tilt direction. It doesn't tell me the actual angle the drone is sitting at.

**Why multiply by M if I already have the tilt uncertainty?**

![Yaw about the vertical leaves gravity unchanged in IMU coordinates. Tilting about a horizontal axis changes its direction in those coordinates.](docs/yaw-and-tilt.png)

The direction of the three-component attitude error vector $\delta\boldsymbol{\theta}$ tells me **which axis I'd rotate about** to correct my estimate. Its length tells me how far to rotate.

If I spin the IMU flat on my desk, I can change its heading by 90° and get the same stationary accelerometer reading. If I lift one edge, the reading changes. So gravity constrains two components of the rotation error. The third, rotation about the vertical, is yaw.

Let $\hat{\mathbf z}$ be `local_z`. To keep only the tilt components, I subtract the part of the rotation vector parallel to the vertical.

```math
M\,\delta\boldsymbol{\theta}
=\delta\boldsymbol{\theta}-\hat{\mathbf z}(\hat{\mathbf z}^{\top}\delta\boldsymbol{\theta}),
\qquad M=I_3-\hat{\mathbf z}\hat{\mathbf z}^{\top}.
```

If the IMU's third axis is vertical, $M=\mathrm{diag}(1,1,0)$. If I mount it at an angle, the same formula still picks out the plane perpendicular to the measured vertical.

I apply that projection to `S_tilt` and assign yaw a separate standard deviation of 1°. I use a EuRoC ground-truth attitude sample to align my initial heading. The 1° is my assumption about the remaining heading uncertainty. The accelerometer can't give me that number.

```math
P_{\theta\theta}
=\underbrace{(M S_{\mathrm{tilt}})(M S_{\mathrm{tilt}})^\top}_{\mathrm{tilt}}
+\underbrace{\sigma_\psi^2\hat{\mathbf z}\hat{\mathbf z}^\top}_{\mathrm{yaw}}.
```

This is `var_δθ`, the $3\times3$ attitude block of my initial covariance matrix. The first term gives me uncertainty about the two tilt axes. The second puts uncertainty back along the one axis gravity can't resolve.

### IMU and Leica Timestamp Alignment

The Leica tracks a prism mounted on the drone. I wanted to use those position measurements to correct the drift from integrating the IMU readings. The first issue I ran into was figuring out when to make that correction.

My IMU samples are roughly 5 ms apart. The median gap between Leica readings is 51 ms, and some gaps exceed 100 ms. If I simply took every tenth IMU reading and paired it with the next Leica reading, I'd gradually end up comparing positions at different times.

One of my earlier attempts at working with the two datasets is in [yaw_correction.py](yaw_correction.py). I differentiated the Leica positions to get velocity, then differentiated again to get acceleration. I wanted to see when the drone was accelerating horizontally. What I underestimated was how much taking two derivatives would amplify the noise.

For equally spaced readings, the simplest example is

```math
a_k\approx\frac{p_{k+1}-2p_k+p_{k-1}}{\Delta t^2}.
```

Say the middle reading is off by just 1 mm and the other two are exact. With 50 ms between readings, that one error contributes $2(0.001)/(0.05)^2=0.8$ m/s² of apparent acceleration. My script accounts for unequal time intervals, but I'm still dividing noisy differences by small numbers twice.

I ended up keeping the Leica measurements as positions. In [propogation.py](propogation.py), I use the first IMU timestamp as my time origin, convert nanoseconds to seconds, subtract a fixed 135 ms from the Leica timestamps and discard negative times. I treat that offset as an assumption. I still need to verify it independently.

I use the same 22–31 s stationary window for both sensors. I assume the drone is at rest during this window. That gives me zero velocity, but I still need its position in the global frame. I use the mean of the 155 Leica readings to initialize position and their sample variances to build the diagonal measurement covariance $V$.

The standard deviations along the three axes came out to 0.408, 0.159 and 0.090 mm. Those numbers tell me how tightly the readings cluster while the prism is stationary. How well they describe the measurement error in flight is a separate question.

After calibration, I check which Leica timestamps fall between consecutive IMU timestamps. I apply the position update in that interval without interpolating the state to the exact measurement time.

### From IMU Position to Prism Position

Suppose I hold the IMU fixed and rotate the drone about it. The IMU hasn't translated, but the prism has moved. If I compare the Leica reading directly to my estimated IMU position, the filter can mistake that offset for a position error.

The [Leica calibration file](leica0/sensor.yaml) gives me the vector from the IMU to the prism in body coordinates. Its length is about 14.3 cm.

```math
\mathbf r=\begin{bmatrix}0.0748903\\-0.0184772\\-0.120209\end{bmatrix}\ \mathrm{m}.
```

I rotate that offset into the global frame and add it to the IMU position. At initialization I do the reverse.

```math
h(\mathbf x)=\mathbf p+R\mathbf r,
\qquad \mathbf p_0=\bar{\mathbf z}_{\mathrm{Leica}}-R_0\mathbf r.
```

I use the measured prism position minus the predicted prism position as my innovation. The Leica reading itself includes measurement noise.

```math
\mathbf z=h(\mathbf x_{\mathrm{true}})+\boldsymbol{\nu},
\qquad \mathbf y=\mathbf z-(\mathbf p+R\mathbf r).
```

### Measurement Jacobian and Kalman Gain

How much of that difference came from an error in position and how much came from an error in attitude?

Using the right-multiplicative convention from earlier, I can expand the true prism position about my estimate.

```math
\begin{aligned}
h(\mathbf x_{\mathrm{true}})
&=\mathbf p+\delta\mathbf p+R\,\mathrm{Exp}(\delta\boldsymbol{\theta})\mathbf r \\
&\approx\mathbf p+\delta\mathbf p+R(I_3+[\delta\boldsymbol{\theta}]_\times)\mathbf r.
\end{aligned}
```

Subtracting the predicted position cancels the two terms I already know. Reversing the order of the cross product gives me the minus sign in my Jacobian.

```math
\begin{aligned}
\mathbf y &\approx \delta\mathbf p+R(\delta\boldsymbol{\theta}\times\mathbf r)+\boldsymbol{\nu} \\
&=\delta\mathbf p-R[\mathbf r]_\times\delta\boldsymbol{\theta}+\boldsymbol{\nu}.
\end{aligned}
```

Reading off the coefficients in the same order as my 18-component error state gives

```math
H=\begin{bmatrix}I_3 & 0 & -R[\mathbf r]_\times & 0 & 0 & 0\end{bmatrix}.
```

If I put the prism directly on the IMU, $\mathbf r=0$ and the attitude block disappears. That was a useful way to check what this term actually does.

Assuming the measurement noise is independent of the prior error, the covariance of the innovation is $S=HPH^\top+V$. The cross-covariance between the state error and the innovation is $PH^\top$. To see where the gain comes from, I write the error left after a linear correction as $\mathbf e=\delta\mathbf x-K\mathbf y$. The least-squares choice of $K$ makes that remaining error uncorrelated with the innovation.

```math
\begin{aligned}
0&=\mathrm{Cov}(\mathbf e,\mathbf y)=PH^\top-KS,\\
K&=PH^\top S^{-1},\qquad \widehat{\delta\mathbf x}=K\mathbf y.
\end{aligned}
```

This also answers a question I had about the zeros in $H$. How can a position reading correct my velocity? Propagating $P$ builds up correlations between position and velocity. Those enter the velocity rows of $K$ through the product $PH^\top$.

**Why did I calculate `S_inv`?**

I followed the equation literally. My code forms the inverse of $S$ and multiplies by it. But one line earlier I already had $KS=PH^\top$. Transposing both sides gives a linear system I can solve directly.

I computed the gain both ways at each of the 2,572 Leica updates. I used the Frobenius norm to compare all 54 entries of the two gain matrices, taking the gain from the explicit inverse as my reference.

```python
S = H @ P @ H.T + V
K1 = P @ H.T @ np.linalg.inv(S)
K2 = np.linalg.solve(S.T, (P @ H.T).T).T

relative_difference = (
    np.linalg.norm(K1 - K2, 'fro')
    / np.linalg.norm(K1, 'fro')
)
```

The largest relative difference was about $3\times10^{-16}$. I'd use the solve going forward.

### Error Injection and Covariance Reset

Once I have the estimated error, I add the position, velocity and bias corrections to their respective estimates. I keep gravity fixed. For attitude, I use the small-angle quaternion from (2), multiply on the right and normalize.

```math
\widehat{\delta q}\approx
\begin{bmatrix}1\\ \tfrac12\widehat{\delta\boldsymbol{\theta}}\end{bmatrix},
\qquad q^+=q\otimes\widehat{\delta q}.
```

The small angle here is the correction at a single Leica update. I checked its magnitude over this run. The median was about 0.056° and the largest was 4.55°. That gives me some justification for the approximation on this recording, although a small correction alone can't tell me how close I am to the true attitude.

**What exactly am I resetting?**

I had to stop for a moment at the little plus sign on $\delta q^+$ in Solà's equation (235). I just corrected my estimate of the drone's attitude. The drone itself hasn't rotated in the process. I should be able to write the same true attitude using either estimate.

```math
q_{\mathrm{true}}=q\otimes\delta q=q^+\otimes\delta q^+.
```

Here $q^+$ is my updated estimate and $\delta q^+$ is the rotation still required to get from that estimate to the true attitude. Substituting the injection equation and cancelling the old nominal quaternion gives

```math
\delta q^+=(q^+)^*\otimes q\otimes\delta q
=\widehat{\delta q}^{\,*}\otimes\delta q.
```

If my correction were exact, the last product would give the identity quaternion. In practice I can reset my **estimated** error to zero because I've applied the correction. I still have uncertainty about the error that remains.

To get the reset Jacobian $G$, I expand the vector part of that last Hamilton product. Taking the conjugate reverses the sign of the correction's vector part. Keeping the cross product gives

```math
\begin{aligned}
\tfrac12\delta\boldsymbol{\theta}^+
&\approx \tfrac12\delta\boldsymbol{\theta}-\tfrac12\widehat{\delta\boldsymbol{\theta}}
-\tfrac14\widehat{\delta\boldsymbol{\theta}}\times\delta\boldsymbol{\theta},\\
\delta\boldsymbol{\theta}^+
&\approx -\widehat{\delta\boldsymbol{\theta}}
+\left(I_3-\tfrac12[\widehat{\delta\boldsymbol{\theta}}]_\times\right)\delta\boldsymbol{\theta}.
\end{aligned}
```

Why keep a product of two small angles? I'm about to differentiate with respect to the old error, holding the correction fixed. That product leaves a term that's first order in the correction.

```math
G_\theta=\frac{\partial\delta\boldsymbol{\theta}^+}{\partial\delta\boldsymbol{\theta}}
\approx I_3-\tfrac12[\widehat{\delta\boldsymbol{\theta}}]_\times,
\qquad G=\mathrm{diag}(I_6,G_\theta,I_9).
```

For each additive state, the derivative of the error after subtracting a fixed correction is the identity matrix. That's why only the attitude block differs from the identity in `G_Jacobian`.

I combined two operations in one line in [propogation.py](propogation.py). Written separately, the Joseph update gives the uncertainty after using the Leica reading, and the reset expresses that uncertainty relative to the corrected attitude.

```math
\begin{aligned}
P_{\mathrm{Joseph}}&=(I_{18}-KH)P(I_{18}-KH)^\top+KVK^\top,\\
P^+&=G P_{\mathrm{Joseph}}G^\top.
\end{aligned}
```

## Results and Consistency Checks

### What Went Wrong in the First Run?

I expected an average NIS of 3 for a three-dimensional position measurement. I got **1280.29**. The first thing I looked at was how I calculated the measurement covariance $V$.

I took nine seconds of Leica readings while the drone was sitting still and calculated the variance along each axis. On the $y$ axis, that gave me a standard deviation of just 0.16 mm. I used that same value for the entire flight. Once the drone started moving, even a few milliseconds of timing error could put the prism several millimetres away from where I expected it to be.

![NIS.py output showing a mean NIS of 1280.285 and per-axis standard deviations in millimetres](docs/nis-output.png)

**For the second run**, I used the ground truth position and attitude to work out where the prism was during flight, $\mathbf p+R\mathbf r$. I tried shifting the Leica timestamps in 1 ms steps. The best match was the same 135 ms I was already subtracting. What I changed was $V$. I took the variance of the remaining differences along each axis and used those three values for the whole flight.

My average NIS dropped to **12.16**, even though the innovations actually spread out more on all three axes. How? On the $y$ axis alone, I'd gone from assuming 0.16 mm of measurement uncertainty to 5.33 mm. That increased the uncertainty in my prediction of the Leica reading, $S=HPH^\top+V$, so the same gap between my prediction and the measurement counted less toward the NIS.

![Follow-up run showing a mean NIS of 12.162](docs/nis-output-follow-up.png)

**For the third run**, I asked myself why I'd use the same $V$ while hovering and flying at full speed. If my timestamp is off by 10 ms at 1 m/s, I'm off by 10 mm. At 3 m/s, that same delay costs me 30 mm.

I went back to my original $V$ from when the drone was sitting still. To estimate how much uncertainty to add, I divided the distance between the time-aligned Leica and ground truth prism positions by the ground truth speed at each reading and averaged the squared results. That gave me the equivalent of about 9.5 ms of timing error. It's a rough estimate since other errors also contribute to those differences. At each Leica update, I used my estimated speed to adjust $V$.

$$
V = V_{\mathrm{still}} + \|\mathbf v\|^2 (8.98 \times 10^{-5}\,\mathrm{s}^2) I_3.
$$

My average NIS came down to **6.95**. I also switched from explicitly inverting $S$ to using `np.linalg.solve` for the gain and NIS. When I reran it with the old inverse calculation and the same speed-dependent $V$, I still got 6.95. The first array below shows the measurement standard deviations at the last update only, since $V$ now changes throughout the flight.

![Third run showing a mean NIS of 6.9515](docs/nis-output-third.png)

I'm still over twice the expected mean of 3. My innovations are still larger than the filter expects, and a lower NIS alone doesn't tell me whether my position estimate got any better.

### Predicted Uncertainty vs. Observed Innovations

### Normalized Innovation Squared (NIS)

Before each Leica update, I compare the measured prism position with my prediction. I use the innovation $\mathbf y$ and its predicted covariance $S$ to calculate the NIS.

```math
\begin{aligned}
\mathbf y &= \mathbf z-h(\mathbf x)=\mathbf z-(\mathbf p+R\mathbf r),\\
S &= HPH^\top+V,\\
\epsilon_{\mathrm{NIS}} &= \mathbf y^\top S^{-1}\mathbf y.
\end{aligned}
```

If the innovation is Gaussian with mean zero and covariance $S$, I can write $S=LL^\top$ and solve $L\mathbf u=\mathbf y$. This gives me three independent standard normal variables, one for each dimension of the Leica measurement. The sum of their squares follows a chi-square distribution with three degrees of freedom.

```math
\epsilon_{\mathrm{NIS}}=\mathbf u^\top\mathbf u
=u_1^2+u_2^2+u_3^2\sim\chi^2_3,
\qquad \mathbb E[\epsilon_{\mathrm{NIS}}]=3.
```

```python
import numpy as np

import propogation as mekf

NIS = []
for i in range (len(mekf.surprise_list)):
    NIS.append(np.dot((mekf.surprise_list[i]).T,(mekf.S_list[i]) @ (mekf.surprise_list[i])))
print(np.mean(NIS))
print(np.sqrt(np.diag(mekf.V)) * 1000)
print(np.std(mekf.surprise_list, axis=0) * 1000)
```

## Limitations and Next Steps

### Separating Timing Errors from Measurement Noise

### Planned Validation Against EuRoC Ground Truth

### Planned Monte Carlo Validation

## References

[^notes]: The bookmarks use my original notebook page numbers. On page 58, the opening line should read $E[s^2] = \sigma^2$, as shown in the final line.
