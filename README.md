# Error-State Kalman Filter from Scratch: IMU + Laser Tracker on EuRoC

I built an 18-state error-state Kalman filter (a multiplicative EKF) in Python and ran it on real flight data, the Machine Hall 01 recording from the [EuRoC MAV dataset](https://projects.asl.ethz.ch/datasets/euroc-mav/). It integrates a 200 Hz IMU and corrects the drift with position readings from a Leica laser tracker, about 20 per second. I derived the math by hand from Joan Solà's paper and wrote the filter with NumPy, without a filtering library.

![Filter path on top of ground truth, and the distance between them over time](docs/path-vs-truth.png)

The first complete run tracked the drone well, but the filter was badly overconfident about it. This is how I brought that down:

| Run | What changed | Mean NIS (ideal: 3) |
|---|---|---:|
| 1 | Leica noise measured with the drone sitting still | 1280.29 |
| 2 | Leica noise measured in flight | 12.16 |
| 3 | Leica noise that grows with the drone's speed | **6.95** |

It's better, but it's not finished. A perfectly consistent filter would average 3. The [debugging story](#from-1280-to-7) and the [limitations](#limitations) are below, and the full math is in [DERIVATIONS.md](DERIVATIONS.md).

## Why I Built This

In the summer of 2026, I started looking into how I could build a model rocket capable of landing itself propulsively. Given the resources available online, I could've moved fairly quickly, but I wanted to understand the guidance, navigation and control (GNC) theory behind it. I started with navigation by working through Solà's *Quaternion Kinematics for the Error-State Kalman Filter*.

Coincidentally, a payload project I'm part of at Penn State's Student Space Programs Laboratory (SSPL) needed a navigation system. EuRoC is my test bench for it. The plan is to port the filter to C on a Teensy 4.1, with GPS and barometer readings doing the job the Leica does here, and fly it in spring 2027.

**Why this filter?** I'd never worked with the math behind navigation before, so I wanted a rigorous introduction that I could still implement from scratch in a semester. I also looked at the Unscented Kalman Filter and the Invariant EKF. I settled on the multiplicative EKF because I could work through the quaternion kinematics and see how they fit into the filter, from prediction to correction.

## How It Works

The filter keeps two things: its best estimate of the state, and how wrong that estimate could be.

```math
\begin{aligned}
\mathbf{x} &= (\mathbf{p},\ \mathbf{v},\ q,\ \mathbf{a}_b,\ \boldsymbol{\omega}_b,\ \mathbf{g}) && \text{estimate} \\
\delta\mathbf{x} &= (\delta\mathbf{p},\ \delta\mathbf{v},\ \delta\boldsymbol{\theta},\ \delta\mathbf{a}_b,\ \delta\boldsymbol{\omega}_b,\ \delta\mathbf{g}) \in \mathbb{R}^{18} && \text{error}
\end{aligned}
```

That's position, velocity, attitude, accelerometer bias, gyro bias and gravity. The quaternion has four numbers, but a rotation can only be wrong in three ways, so the attitude error has three. I hold gravity fixed in the code.

**Every IMU reading (5 ms)**, I integrate the estimate and grow its covariance $P$:

```math
\begin{aligned}
\mathbf{a} &= R(\mathbf{a}_m-\mathbf{a}_b)+\mathbf{g} \\
\mathbf{p} &\leftarrow \mathbf{p}+\mathbf{v}\Delta t+\tfrac12\mathbf{a}\Delta t^2 \\
\mathbf{v} &\leftarrow \mathbf{v}+\mathbf{a}\Delta t \\
q &\leftarrow q\otimes\left(q_{\mathrm{mid}}+\frac{\Delta t^2}{24}\begin{bmatrix}0\\ \boldsymbol{\omega}_n\times\boldsymbol{\omega}_{n+1}\end{bmatrix}\right) \\
P &\leftarrow F_xPF_x^\top+F_iQ_iF_i^\top
\end{aligned}
```

**Every Leica reading**, I compare where the prism is with where the filter thinks it is. The prism sits about 14 cm from the IMU, at $\mathbf{r}$ in body coordinates, so I have to rotate that arm along with the drone:

```math
\begin{aligned}
\mathbf{y} &= \mathbf{z}-(\mathbf{p}+R\mathbf{r}), & H &= \begin{bmatrix}I_3 & 0 & -R[\mathbf{r}]_\times & 0 & 0 & 0\end{bmatrix} \\
S &= HPH^\top+V, & K &= PH^\top S^{-1}, \qquad \widehat{\delta\mathbf{x}}=K\mathbf{y}
\end{aligned}
```

Then I add the correction to the estimate, using $`q\leftarrow q\otimes\delta q`$ for the attitude, and reset the error to zero.

## What I Struggled With

### The first section of the paper took me a month

At this point I'd taken undergraduate differential equations, vector calculus, linear algebra and physics. It took me a month to decipher the first section of the paper. Once I got used to the notation, I worked through the second and third sections in just two weeks. I felt that was worth sharing because of how much time I spent on those first few pages.

### What the right Jacobian is actually for

This one kept coming back. I kept confusing $\boldsymbol{\theta}$, $\delta\boldsymbol{\theta}$ and $\delta\boldsymbol{\phi}$. I also thought the right Jacobian was there to fix the quaternion drifting off unit length. It isn't. Normalizing takes care of that.

If I nudge the rotation vector by $\delta\boldsymbol{\theta}$, the rotation itself doesn't move by exactly $\delta\boldsymbol{\theta}$, because rotations about different axes don't just add. The right Jacobian is the conversion between the two:

```math
\mathrm{Exp}(\boldsymbol{\theta}+\delta\boldsymbol{\theta})\approx\mathrm{Exp}(\boldsymbol{\theta})\,\mathrm{Exp}\!\left(J_r(\boldsymbol{\theta})\,\delta\boldsymbol{\theta}\right)
```

In the filter, a gyro bias error nudges the rotation vector during every step. That's why $J_r$ sits in the block of $F_x$ that turns gyro bias error into attitude error.

<p align="center"><img src="docs/notebook-right-jacobian.jpg" width="420" alt="Notebook page deriving the right Jacobian of SO(3)"></p>

### Gravity can't tell me which way I'm facing

With the drone sitting still, the accelerometer tells me which way is up, which fixes roll and pitch. It says nothing about yaw.

I thought I had a way around it: mount the chip at an angle, so that spinning about the vertical would change what each axis reads. Then I worked it out. If I spin the whole drone by $\psi$ about the vertical, its attitude becomes $R_z(\psi)R$, and gravity in the IMU's frame is

```math
\left(R_z(\psi)R\right)^\top\mathbf{g}=R^\top R_z(\psi)^\top\mathbf{g}=R^\top\mathbf{g}.
```

The yaw cancels, because spinning about gravity doesn't move gravity. The angle I mount the chip at is inside $R$, so it can't help.

Next I tried to get the heading from the Leica. If the drone accelerates sideways, the IMU and the Leica both see it, and the angle between the two directions is the missing yaw. That's [yaw_correction.py](yaw_correction.py). It meant differentiating the Leica positions twice:

```math
a_k\approx\frac{p_{k+1}-2p_k+p_{k-1}}{\Delta t^2}
```

With 50 ms between readings, a single reading that's off by 1 mm shows up as $`2(0.001)/(0.05)^2=0.8\ \mathrm{m/s^2}`$ of acceleration that never happened. I dropped the idea. Here I take the starting heading from EuRoC's ground truth and give it 1° of uncertainty. On the rocket, I plan to measure it on the pad with a compass.

### How a position reading can fix velocity

The Leica only measures position, and the velocity column of $H$ is zero. So how does the filter correct velocity?

The answer is in $PH^\top$. It's a snapshot of how the error in each state is correlated with the error in the predicted reading. A velocity error turns into a position error over time, so propagating $P$ ties the two together:

```math
K=\frac{\text{how each error is correlated with the predicted reading}}{\text{how much the reading should miss by}}=PH^\top S^{-1}
```

If the filter finds out that its position is off, that correlation tells it how much of the blame belongs to velocity.

<p align="center"><img src="docs/notebook-prism-jacobian.jpg" width="420" alt="Notebook page deriving the prism measurement Jacobian"></p>

## From 1280 to 7

### Checking whether the filter knows how wrong it is

Before each Leica update, the filter predicts the reading and also predicts how far off it should be ($S$). The normalized innovation squared (NIS) compares the actual miss to that:

```math
\epsilon_{\mathrm{NIS}}=\mathbf{y}^\top S^{-1}\mathbf{y},\qquad \mathbb{E}[\epsilon_{\mathrm{NIS}}]=3\ \text{for a consistent filter}
```

The 3 comes from the three axes of a position reading. My first run gave this:

![First run, with a mean NIS of 1280](docs/nis-output.png)

I got **1280.29**. Look at the middle number in each array. I'd given the filter a standard deviation of 0.16 mm for the Leica's $y$ reading. The difference between that reading and my prediction had a standard deviation of 7.55 mm. Where did I get 0.16 mm from?

### What went wrong in the first run?

I'd measured the Leica noise from nine seconds of the drone **sitting still**. I first suspected something fixed, like a loose screw or a wrong prism position. But a fixed offset doesn't care how fast the drone is moving, and NIS did:

| Drone speed (m/s) | Updates | Mean NIS, first run |
|---|---:|---:|
| under 0.05 | 248 | 8 |
| 0.05 to 0.3 | 437 | 172 |
| 0.3 to 0.7 | 1330 | 792 |
| 0.7 to 1.2 | 533 | 3330 |
| over 1.2 | 24 | 16125 |

An error that grows with speed looks like a clock problem. If a reading is stamped late by $\tau$, the drone has already moved by about $\mathbf{v}\tau$.

### Measuring the delay

My filter already subtracted 135 ms from the Leica timestamps, but I'd never checked that number myself. In [offset.py](offset.py), I shift the Leica clock by $s$, look up where the prism really was at that time, and keep the shift with the smallest miss:

```math
\hat{s}=\arg\min_s\sqrt{\frac{1}{3N}\sum_{i=1}^{N}\left\lVert\mathbf{z}_i-\left(\mathbf{p}+R\mathbf{r}\right)_{\mathrm{true}}(t_i-s)\right\rVert^2}
```

![RMS miss against the shift, with a minimum at 135 ms](docs/leica-delay.png)

I got 135 ms again, so I left the timestamps alone. For the second run, all I changed was $V$. After lining up the readings with ground truth, I measured the spread of the remaining differences along each axis. I got standard deviations of 1.87, 5.33 and 1.59 mm. I squared those three numbers in metres and put them on the diagonal of $V$ for the whole flight.

![Second run, with a mean NIS of 12.16](docs/nis-output-follow-up.png)

My average NIS dropped to **12.16**. But look at the $y$ axis again. The spread of my innovations actually went up from 7.55 to 8.28 mm. So how did the NIS come down? I'd raised the Leica standard deviation on that axis from 0.16 to 5.33 mm. Since $S=HPH^\top+V$, the filter now expected a much wider spread. The same miss counted less toward the NIS.

### Making the noise depend on speed

For the third run, I went back to the readings I took sitting still. Why? If my timestamp is off by 10 ms while the drone is sitting still, the prism hasn't moved. At 1 m/s, that same 10 ms puts it 10 mm away. So I kept the 135 ms correction and tried to estimate how much timing error $\tau_i$ might be left.

My first attempt was to get $\tau_i$ by subtracting timestamps, but that always gives zero. It took me a while to understand why. Once I interpolate the ground truth to the Leica's time, the two times match by construction. A timestamp can't tell me that it's wrong. Only the position can, because a late reading shows up in the wrong place:

```math
\Delta_i=\mathbf{v}_i\tau_i+\tfrac12\mathbf{a}_i\tau_i^2\approx\mathbf{v}_i\tau_i
\qquad\Rightarrow\qquad
|\tau_i|\approx\frac{\lVert\Delta_i\rVert}{\lVert\mathbf{v}_i\rVert}
```

I dropped the acceleration term because $\tau$ is tiny. At 1 m/s and 1 m/s², a 10 ms delay gives 10 mm from the first term and 0.05 mm from the second.

I also almost took the variance of these with `np.var`, which subtracts the mean first. Since they're all positive, that would have thrown away most of the delay. What I need is their mean square:

```math
\overline{\tau^2}=\frac1N\sum_{i=1}^{N}\frac{\lVert\Delta_i\rVert^2}{\lVert\mathbf{v}_i\rVert^2}=8.98\times10^{-5}\ \mathrm{s^2}
\qquad\Rightarrow\qquad \tau_{\mathrm{rms}}\approx9.5\ \mathrm{ms}
```

![Distance from ground truth against speed for each Leica reading](docs/miss-vs-speed.png)

So now the Leica noise starts at what I measured sitting still and grows with the filter's own speed estimate:

```math
V=V_{\mathrm{still}}+\lVert\mathbf{v}\rVert^2\,\overline{\tau^2}\,I_3
```

![Third run, with a mean NIS of 6.95](docs/nis-output-third.png)

That brought my average NIS down from **12.16 to 6.95**. The first array looks almost like the one from my first run because I'm printing $V$'s standard deviations at the last update only. During the faster parts of the flight, I gave the Leica readings more room to be off.

I also switched from inverting $S$ to using `np.linalg.solve` for the gain and NIS. To see how much that mattered, I tried the old inverse calculation with the same speed-dependent $V$. I still got 6.95. That's closer to 3, but it's still more than twice what I'd expect.

## Results

| | 1. Still noise | 2. In-flight noise | 3. Speed-dependent noise |
|---|---:|---:|---:|
| Mean NIS (ideal: 3) | 1280.29 | 12.16 | **6.95** |
| Median NIS (ideal: 2.4) | 173.8 | 7.0 | **3.8** |
| Updates above the 95% limit of 7.81 (ideal: 5%) | 90% | 46% | **25%** |
| Median position error | **0.44 cm** | 0.69 cm | 0.77 cm |
| Median attitude error | 1.93° | 1.70° | **1.32°** |

All three runs use the same 2,572 Leica updates. Errors are against EuRoC's ground truth, over the whole recording.

Position got slightly **worse** as the filter got more honest. That makes sense: with less trust in the Leica, it follows each reading less closely. In exchange, attitude improved by about a third, and the filter's own uncertainty is much closer to the truth.

![NIS at each Leica update in the final run](docs/nis-over-time.png)

## What I Learned

- **A filter can track well and still be wrong about itself.** My first run was within half a centimetre and had a NIS of 1280.
- **Measure noise in the conditions you'll use it in.** Nine quiet seconds on the ground told me nothing about the sensor in flight.
- **Look at how an error behaves before guessing at its cause.** Sorting NIS by speed is what pointed to the clock.
- **Tuning isn't the same as finding the cause.** I could have raised $V$ until NIS hit 3, and I wouldn't have learned about the delay.

## Limitations

- **The filter is still overconfident.** NIS is about twice what it should be, and 25% of updates land above the 95% limit. Some of that is probably in the process noise and $P$, which I haven't tuned.
- **The speed term is deliberately cautious.** I treat the whole miss as a delay and put the full 9.5 ms on all three axes. Splitting it evenly between them gives a NIS of 11.7, so a good part of the drop from 12.16 to 6.95 comes from that choice.
- **Ground truth isn't fully independent here.** I used it for the starting heading, the Leica delay and the speed term. EuRoC's ground truth is also computed partly from the same Leica readings.
- **It's one recording.** I haven't tested these values on the other EuRoC flights.

## What's Next

- **NEES.** NIS only checks the filter against the Leica. NEES checks the full error against ground truth: $`\epsilon_{\mathrm{NEES}}=\delta\mathbf{x}^\top P^{-1}\delta\mathbf{x}`$.
- **Monte Carlo runs** with simulated noise, so the statistics don't depend on a single flight.
- **Finding the GPS delay without ground truth.** On the rocket I won't have any. Running the filter with 21 different Leica shifts and keeping the one with the smallest innovations gives 0.14 s here, close to the 0.135 s I got from ground truth ([offset_imu.py](offset_imu.py)). I plan to do the same with GPS.
- **The C port** to the Teensy 4.1 for the SSPL payload.

## Running It

The EuRoC files the filter needs are already in the repo.

```bash
pip install -r requirements.txt
python NIS.py        # runs the filter and prints the mean NIS
python offset.py     # measures the Leica delay and the leftover lateness
python figures.py    # remakes the plots above
```

| File | What it does |
|---|---|
| [propogation.py](propogation.py) | The filter: calibration, propagation, Leica update, injection and reset |
| [NIS.py](NIS.py) | Consistency check |
| [offset.py](offset.py) | Leica clock delay and speed-dependent noise, using ground truth |
| [offset_imu.py](offset_imu.py) | Leica clock delay without ground truth |
| [figures.py](figures.py) | Plots in this README |
| [sigma_slider.py](sigma_slider.py) | Chi-square test for whether the drone is still or moving |
| [yaw_correction.py](yaw_correction.py) | My earlier attempt at finding the heading from Leica acceleration |
| [bias_intuition.py](bias_intuition.py), [P_matrix.py](P_matrix.py) | Early scripts for the gyro bias and the initial covariance |

## Derivations

- [DERIVATIONS.md](DERIVATIONS.md): the full math, typed up
- [Kinematics and MEKF notes](docs/Kinematics.pdf) (16 pages, handwritten)
- [Statistics and uncertainty notes](docs/Statistics.pdf) (8 pages, handwritten)
- [Complete notebook](docs/Complete-Notebook.pdf) (68 pages, 44 MB)

## How I Used AI

I used Claude as a tutor while building this. It asked me questions, checked my code and ran extra tests on copies of the filter. It also wrote a few lines of the code, plus `figures.py` and `offset_imu.py`. I used Claude and ChatGPT to help write and edit this README. The handwritten derivations are mine.

## References

1. J. Solà, *Quaternion Kinematics for the Error-State Kalman Filter*, 2017. [arXiv:1711.02508](https://arxiv.org/abs/1711.02508)
2. M. Burri et al., "The EuRoC Micro Aerial Vehicle Datasets," *International Journal of Robotics Research*, 2016. [doi:10.1177/0278364915620033](https://doi.org/10.1177/0278364915620033)
3. G. B. Arfken, H. J. Weber and F. E. Harris, *Mathematical Methods for Physicists*, 7th ed., Chapter 23 (probability and statistics)
