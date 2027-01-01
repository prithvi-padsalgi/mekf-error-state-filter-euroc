# Monte Carlo: Is It My Math or My Noise?

On the real flight, my filter's mean NIS is **6.95**. A filter that knows how wrong it is would average 3, so mine is overconfident.

TO remedy this, I built a flight where I know everything. I took a true path, made up the sensor readings a drone would have seen along it, and added noise with exactly the sizes my filter assumes. Then I ran the filter on 50 of those flights.

![Mean NIS of 50 simulated flights, all close to 3, with the real flight at 6.95](docs/monte-carlo-nis.png)

| | Mean NIS |
|---|---:|
| What a consistent filter should get | 3 |
| 50 simulated flights, average | **3.00** |
| Single simulated flights | 2.91 to 3.12 |
| The real flight | **6.95** |

When the noise really is what I told the filter, the filter is as sure of itself as it should be. That makes the math I tested an unlikely cause of the 6.95. The real sensors not matching my $Q$ and $V$ is now the most likely one. It isn't proven, and [some things aren't tested yet](#what-this-doesnt-prove).

The code is [monte_carlo.py](monte_carlo.py). The filter itself is explained in the [README](README.md).

**Contents:** [Key insights](#key-insights) · [The idea](#the-idea) · [How I built it](#how-i-built-it) · [What I struggled with](#what-i-struggled-with) · [Results](#results) · [What this doesn't prove](#what-this-doesnt-prove) · [What I learned](#what-i-learned) · [What's next](#whats-next)

## Key Insights

1. **Same flight, same sigmas, new random draws.** Monte Carlo asks one question: when the noise really matches $Q$ and $V$, are the filter's misses as big as it says they'll be?
2. **Perfect sensor readings are my own filter run backwards.** With no noise, running them forwards has to land back on the truth, and it does.
3. **The true path is the one my perfect readings follow, not the ground truth file.** They end up as much as 23 mm apart, which is more than my Leica noise. Using the file wouldn't crash. It would just make a good filter look bad.
4. **No real Leica reading goes into the simulation.** I make my own, from the true position plus noise drawn from $V$.
5. **The Leica noise $V$ covers random misses that average to zero.** A constant delay isn't one of those. A small *random* timing error is, and it moves the reading by $`\mathbf{v}\,\delta t`$, which is why $V$ grows with speed.
6. **Whatever I simulate, the filter has to know about, and the other way around.** The delay and the marker offset have to be in both or in neither.
7. **The covariance $P$ can start at zero,** because I put the filter exactly on the truth. Then it grows with every IMU step and shrinks with every Leica reading.
8. **White noise forgets, and a bias remembers.** So the bias is a running total of small random steps, and it does far more damage.
9. **The simulation really turns the drone with the noisy gyro. The right Jacobian only predicts what that does.** Monte Carlo compares the two.
10. **The filter only gets to use what it would really know:** its own attitude, velocity and bias estimates, never the true ones.
11. **Without the Leica, the position drifts by hundreds of metres in 152 seconds. With it, by about 2 cm at most.**
12. **The filter averages 3.00 when the noise is what I told it, and 6.95 on the real flight.** That points at $Q$ and $V$ before my math, but the marker offset and NEES are still untested.

## The Idea

$P$ is the filter's claim about how wrong it usually is. One flight gives me one error, and one error can't check a spread. It's like trying to find out if a die is fair by rolling it once.

I can't refly EuRoC 50 times. Even if I could, I'd never know the exact noise on the real sensors. In a simulation I choose both the path and the noise, so there are only two outcomes:

- **NIS comes out at 3.** The math is consistent, and the problem on the real flight is the noise numbers or something I didn't model.
- **NIS comes out above 3.** There's a bug, and no amount of tuning would really fix it.

I'd already tuned my covariances, so at first I didn't see the point of this. But tuning picks the noise numbers. Monte Carlo checks the filter that uses them. Tuning can even hide a bug, because a bigger $Q$ or $V$ covers it up.

## How I Built It

### 1. A perfect accelerometer

My filter turns an accelerometer reading into an acceleration. Here I know the acceleration and need the reading, so I run the same equation backwards:

```math
\mathbf{a}_i=\frac{\mathbf{v}_{i+1}-\mathbf{v}_i}{\Delta t},\qquad
\mathbf{a}_m=R_i^\top(\mathbf{a}_i-\mathbf{g})
```

The velocities and attitudes come from EuRoC's ground truth. I'm not claiming they're exactly what the drone did. I'm *declaring* that path to be the truth for my simulated flight.

### 2. A perfect gyro

Same trick. The filter does $`q_{i+1}=q_i\otimes\delta q`$, and I know both attitudes, so I solve for the small turn between them:

```math
\delta q=q_i^*\otimes q_{i+1},\qquad
\theta=2\,\mathrm{atan2}\left(\lVert\delta\mathbf{q}_v\rVert,\ \delta q_w\right),\qquad
\boldsymbol{\omega}_m=\frac{\theta}{\Delta t}\,\frac{\delta\mathbf{q}_v}{\lVert\delta\mathbf{q}_v\rVert}
```

### 3. Check it with no noise

Before adding any noise, I ran the perfect readings through the propagation step. It should land on the true path, and it did. After 152 seconds the velocity was never off by more than 0.0036 m/s, and the attitude by more than 0.004°. What's left is rounding, because the ground truth file only keeps six decimals.

### 4. Add white noise and a wandering bias

EuRoC's datasheet gives noise **densities**. To get the noise on one reading I divide by $\sqrt{\Delta t}$, and to get one step of the bias walk I multiply by it:

```math
\sigma_{\text{reading}}=\frac{\sigma_{\text{density}}}{\sqrt{\Delta t}},\qquad
\mathbf{b}_{i+1}=\mathbf{b}_i+\mathcal{N}\!\left(0,\ \sigma_{\text{walk}}^2\,\Delta t\right)
```

| | Datasheet density | On one reading, or one step |
|---|---:|---:|
| Gyro white noise | 1.6968e-4 rad/s/√Hz | 0.0024 rad/s |
| Accelerometer white noise | 2.0e-3 m/s²/√Hz | 0.028 m/s² |
| Gyro bias walk | 1.9393e-5 rad/s²/√Hz | 1.4e-6 rad/s |
| Accelerometer bias walk | 3.0e-3 m/s³/√Hz | 2.1e-4 m/s² |

These are the same numbers that go into the filter's $Q$.

### 5. A simulated Leica

Each reading is the true position plus noise, with the same speed-dependent $V$ my real filter uses:

```math
\mathbf{z}_k=\mathbf{p}_{\mathrm{true},k}+\mathcal{N}(0,\ V_k),\qquad
V_k=V_{\mathrm{still}}+\lVert\mathbf{v}_k\rVert^2\,\overline{\tau^2}\,I_3
```

The readings arrive at random intervals averaging a little under 20 a second, since the real ones are uneven too. For this first version I put the Leica right on the IMU, so there's no marker offset, and I left out the 135 ms delay.

### 6. Run it 50 times

Every flight follows the same path with the same noise sizes. What changes is the random draws: the white noise, the biases, and when the Leica readings arrive. The filter starts over each time, exactly on the truth, with $P=0$.

### What each piece did to the error

This is where it started to make sense to me. Each row adds one thing:

| | Worst velocity error | Worst attitude error | Worst position error |
|---|---:|---:|---:|
| Perfect IMU, no Leica | 0.0036 m/s | 0.004° | 0.26 m |
| + white noise (5 flights) | 1.3 to 3.1 m/s | 0.2 to 0.3° | 49 to 249 m |
| + bias walk (5 flights) | 8 to 16 m/s | 0.9 to 1.6° | 451 to 891 m |
| + Leica updates (8 flights) | **0.015 to 0.031 m/s** | **0.3 to 0.6°** | **12 to 21 mm** |

White noise partly cancels itself out. A bias keeps pushing the same way, so it does a lot more damage. Then the Leica takes the position error from hundreds of metres to millimetres.

## Results

### NIS over 50 flights

The average is **3.00**, and single flights run from 2.91 to 3.12. Is that spread normal? NIS for a three-axis reading has a variance of 6. With about 2,800 readings in a flight, the mean should scatter by

```math
\sqrt{\frac{6}{2800}}\approx0.046
```

so about 95% of flights should land between 2.91 and 3.09. In my run, 96% did. The real flight's 6.95 is nowhere near that band.

Over 8 flights checked reading by reading, 4.9% of the readings were above the 95% limit of 7.81. It should be 5%. On the real flight it's 25%.

The random numbers are new every time, so the results move a little. The first time I ran all 50, I got 2.99, with single flights from 2.91 to 3.11.

### Propagation on its own

With no Leica, nothing holds the errors back, so this tests $`F_x`$, $`F_i`$ and $`Q_i`$ by themselves. I compared the spread of 400 flights with what $P$ predicted:

![Velocity and attitude error of 400 flights without the Leica, growing as fast as P predicts](docs/monte-carlo-drift.png)

After 152 seconds, the spread is between 0.94 and 1.04 times what $P$ claims on every axis of velocity, attitude and both biases. With 400 flights I can only measure a spread to about 3.5%, so that's as good as this test can show.

### A NIS of 3 can still hide a mistake

Here are my two timing mistakes from the Leica update, put back in and run on the same 8 flights:

| | Mean NIS | Worst attitude error, average | Worst position error, average |
|---|---:|---:|---:|
| Both timing mistakes | 3.01 | 0.59° | 18 mm |
| Fixed | 2.97 | **0.42°** | **14 mm** |

NIS looks fine either way. The Leica only sees position, so a mistake that mostly hurts attitude barely shows up. That's why I still need NEES, which checks every state against the truth.

## What This Doesn't Prove

- **The marker offset isn't simulated.** On the real drone the prism sits about 14 cm from the IMU, and that offset fills the attitude block of $H$. My simulated $H$ is just the identity in the position columns, so that block is untested.
- **It isn't line for line the same filter.** The simulation uses the same $`F_x`$, $`F_i`$, $`Q_i`$, $V$ and reset as [propogation.py](propogation.py), but the loop is its own. It doesn't average the gyro, and it builds $`F_x`$ with the attitude from before the turn. A mistake in the real filter's loop wouldn't show up here.
- **The filter starts perfect.** With $`P_0=0`$, I haven't tested my real starting uncertainty.
- **The noise is well behaved.** Every draw is independent and bell-shaped. There's no vibration, no loose mount and no delay. The real Leica's timing isn't bell-shaped either: most gaps are about 10 IMU rows, but about 1 in 6 is 20 or more.
- **NIS only checks position.** See above.

## What I Learned

The [key insights](#key-insights) are about this simulation. These I'll take to the next one:

- **Tuning and testing are different jobs.** Tuning picks the noise numbers. Monte Carlo tells me if the math deserves them.
- **Run it with zero noise first.** If that isn't perfect, nothing after it means anything.
- **Add one thing at a time.** Going from perfect, to white noise, to bias, to Leica meant I always knew what caused a change.
- **The worst mistakes don't crash.** The wrong true position, the wrong row and the same noise 50 times all ran without an error.
- **Know which sigma you have.** A density, a reading, a step and a variance are four different numbers.
- **One average can hide a lot.** A NIS of 3 didn't catch my timing mistakes.
- **More flights only help slowly.** With $N$ flights, a measured spread is off by about $1/\sqrt{2N}$. That's 10% for 50 flights and about 2% for 1,000.

I also came out of this with a better list of why a filter can be overconfident:

1. The noise numbers are wrong: $Q$, $V$ or $`P_0`$.
2. Something real isn't modelled, like a delay, an offset or vibration.
3. The noise isn't random from one reading to the next.
4. The linearization is bad, because it's built around an attitude that's wrong.
5. There's a bug.

This test is about the last two. The first three mostly show up on real data, so I need both.

## What I Struggled With

### "But the ground truth velocity has noise"

It does, and dividing by 5 ms makes it worse. I thought that ruined the whole idea.

It doesn't, because I'm not trying to recover what the real drone did. Any jitter in $\mathbf{v}$ becomes part of the simulated flight, as if the drone really shook that way. My perfect readings contain the same jitter, so integrating them lands back on $\mathbf{v}$. The only noise I'm testing is the noise I add afterwards, and I know that exactly.

### Why the attitude at the start of the step, and not the middle

I averaged $`q_i`$ and $`q_{i+1}`$ for the accelerometer, because the acceleration $`(\mathbf{v}_{i+1}-\mathbf{v}_i)/\Delta t`$ really belongs to the middle of the step. Physically, that's the better choice.

But it's the wrong choice here. Picture a drone that accelerates straight north while it turns from 0° to 10° during one step. My filter treats it as facing 0° for the whole step:

- If I build the reading with 0°, it says "straight ahead". The filter thinks ahead is north, and it gets north.
- If I build it with 5°, it says "5° to one side". The filter still thinks it's facing 0°, so it ends up 5° off.

The simulated sensor has to undo exactly what the filter will do. Otherwise I get an error with zero noise and blame the filter for it. The same goes for $\Delta t$: I use 1/200 and not the timestamps, because that's what the filter multiplies by later.

It turned out not to matter much here. On this flight, the midpoint raises the worst velocity error from 0.0036 to only 0.0054 m/s, so it was about getting the idea right more than the number.

### Propagating without averaging twice

My first propagation loop overwrote the true $q$ and $\mathbf{v}$ that I needed to compare against. It also put the small turn on the wrong side of $q$, skipped the first reading, and turned the drone *before* using $R$, when the readings were built with the attitude from before the turn.

The interesting one was the gyro averaging. My real filter averages neighbouring readings to get $`\boldsymbol{\omega}_{\mathrm{mid}}`$, since a real gyro reading is the rate at one instant. My perfect readings already cover the whole step. Averaging them again gives 0.14° of attitude error with no noise at all.

### Why I needed a second fake sensor

With only a fake IMU, I'd tested half of the filter. $H$, $K$, $V$ and the reset only run when the Leica does.

I had trouble with what the fake Leica was. I kept asking why I'd use $V$ at all, since the fake Leica is just my perfect readings plus "its own set of noise". That sentence was the answer. $V$ *is* that noise. I use it once to make the readings and once to tell the filter how much to doubt them.

I also thought about using perfect readings with $V=0$. That's consistent, but it skips the question I care about, which is whether the filter weighs the Leica against the IMU properly. A perfect reading with my real $V$ would be wrong the other way, with NIS far below 3. The noise I add has to match the noise I tell the filter about.

This changed how I think about $V$. Any one reading might be perfect, but I'd never know which one, so I always have to be a little skeptical. $V$ is *how* skeptical.

### What the filter is allowed to know

I know the true velocity, attitude and biases in this simulation. The filter doesn't, so it can't touch them. The fake Leica's noise comes from the *true* speed, but the filter has to build its own $V$ from its *estimated* speed.

I'd also made the bias estimates without using them anywhere. I knew they went into $`F_x`$, but that only moves $P$. They also have to be subtracted from the readings where $q$ and $\mathbf{v}$ move. Without that, the filter would work out the bias and never use it.

The last two don't crash. I come back to them [below](#a-nis-of-3-can-still-hide-a-mistake), because NIS hardly noticed.

### Fifty copies of the same flight

In my first version of the 50-run loop, I drew the noise once, above the loop. Every flight came out at exactly 2.964. Everything that uses `rng.normal` has to be redrawn for each flight, along with everything built from it.

I also tried to import NIS from [NIS.py](NIS.py). That's a finished list of the *real* flight's values, so I'd have been averaging the real flight 50 times.

## Running It

```bash
pip install -r requirements.txt
python monte_carlo.py            # 50 flights, about 4 minutes
python monte_carlo_figures.py    # the same, then the two plots above
```

Change `range(50)` to `range(3)` for a quick look.

## Who Wrote What

I worked through this with Claude as a tutor, mostly through hints and questions. I wrote the first versions of the accelerometer, gyro and propagation loops, the Leica update and the 50-run loop, and Claude pointed out or fixed the mistakes described above. $`F_x`$, $`F_i`$, $`Q_i`$, the right Jacobian and the $V$ formula come from my real filter. Claude wrote the a few small helpers when I asked for them, plus `monte_carlo_figures.py`. It also ran the extra checks (the 400 flights, the 8-flight comparisons and the quick test with measured noise) and helped write this page.
