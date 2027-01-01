# Monte Carlo: Is It My Math or My Noise?

On the real flight, my filter's mean NIS is **6.95**. A filter that knows how wrong it is would average 3. So mine is overconfident, and one flight can't tell me why. A bug in my math and a wrong noise number would look the same.

So I built a flight where I know everything. I took a true path, made up the sensor readings a drone would have seen along it, and added noise with exactly the sizes my filter assumes. Then I ran the filter on 50 of those flights.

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

## What I Struggled With

### Running the sensor backwards

My first question was why I was "undoing" anything. In the filter, the sensor gives me $`\mathbf{a}_m`$ and I work out $\mathbf{a}$. In the simulation there's no sensor, so the unknown switches sides.

It took me a few wrong answers to get there. I said a tilted drone reads $R\mathbf{g}$. Then I wrote $`R^\top\mathbf{a}+\mathbf{g}`$, which has gravity's sign flipped and rotates only half of the expression.

What fixed it was remembering what an accelerometer feels. It never feels gravity, only the push from the blades. If the drone tilts and the blades push just as hard, the reading doesn't change at all, because the sensor tilts with the drone. So I find the push in the world frame first, $`\mathbf{a}-\mathbf{g}`$, and *then* rotate it into the body.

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

### The gyro was where I made the most mistakes

- **I looked for $\boldsymbol{\omega}$ in the ground truth file.** There are columns with a `w` in the name, but the `b` in front means *bias*. The file has no angular rate, so it has to come from how $q$ changes.
- **I thought $\delta q$ was $`q\otimes q_L`$.** That gives the *next* attitude. I already knew both attitudes, so I needed $`q_i^*\otimes q_{i+1}`$, with the conjugate on the left because $`q_i`$ is on the left.
- **I took the angle of $`q_i`$ itself.** That's where the drone is pointing, not how much it turned.
- **I swapped the inputs of `arctan2`,** put a `/` where the comma goes, and sliced `q[1:3]`, which grabs two whole rows and not one vector.

I made the same kind of slicing mistake loading the positions. A missing comma took rows instead of columns, and `1:3` stops before $z$. It needed `1:4`.

### Propagating without averaging twice

My first propagation loop overwrote the true $q$ and $\mathbf{v}$ that I needed to compare against. It also put the small turn on the wrong side of $q$, skipped the first reading, and turned the drone *before* using $R$, when the readings were built with the attitude from before the turn.

The interesting one was the gyro averaging. My real filter averages neighbouring readings to get $`\boldsymbol{\omega}_{\mathrm{mid}}`$, since a real gyro reading is the rate at one instant. My perfect readings already cover the whole step. Averaging them again gives 0.14° of attitude error with no noise at all.

I also asked why I start from the true quaternion instead of building everything from the gyro. A gyro only says how much I turned, never which way I was facing when I started.

### Is it $\Delta t$, $\Delta t^2$ or $\sqrt{\Delta t}$?

I'd written the noise as $`\sigma^2\Delta t^2`$ in my notes, so dividing by $\sqrt{\Delta t}$ looked wrong to me. Both are right. They start from different sigmas. Mine is the noise on a *reading*, and the datasheet gives a *density*:

```math
\sigma_{\text{reading}}^2\,\Delta t^2=\frac{\sigma_{\text{density}}^2}{\Delta t}\,\Delta t^2=\sigma_{\text{density}}^2\,\Delta t
```

Mixing them up would matter. Using $\Delta t^2$ with a density would make $Q$ 200 times too small, and the filter would be badly overconfident. My $Q$ uses $\Delta t$ with the densities, which is correct.

### What gets randomized

I first thought I should randomize half of $Q$ over and over. Later I asked if I should randomize the sigmas. Neither. The sigma is the die, and the noise is the roll. $Q$ and $V$ are the filter's claim about the die, so they have to stay fixed, or there's nothing left to test.

### The bias walk and the right Jacobian

White noise forgets the last reading. A bias remembers it, so each bias is the last one plus a small step. In NumPy that's one `np.cumsum`.

I thought the running total was a way to get around the right Jacobian. It isn't. A bias is three plain numbers, and plain numbers add. The right Jacobian only shows up when I add *rotations*.

The simulation doesn't need $`J_r`$ at all, because it takes the biased gyro and actually turns the drone with it. $P$ can't do that, because it's a spread and not a rotation. So $`J_r`$ is the filter's *prediction* of what the simulation does for real, and that's what this test compares.

### Why I needed a second fake sensor

With only a fake IMU, I'd tested half of the filter. $H$, $K$, $V$ and the reset only run when the Leica does.

I had trouble with what the fake Leica was. I kept asking why I'd use $V$ at all, since the fake Leica is just my perfect readings plus "its own set of noise". That sentence was the answer. $V$ *is* that noise. I use it once to make the readings and once to tell the filter how much to doubt them.

I also thought about using perfect readings with $V=0$. That's consistent, but it skips the question I care about, which is whether the filter weighs the Leica against the IMU properly. A perfect reading with my real $V$ would be wrong the other way, with NIS far below 3. The noise I add has to match the noise I tell the filter about.

This changed how I think about $V$. Any one reading might be perfect, but I'd never know which one, so I always have to be a little skeptical. $V$ is *how* skeptical.

### The delay I didn't need to simulate

I expected the 135 ms delay to wreck everything, because it shifts readings along the path and $V$ only describes random misses. At 1 m/s that's 13.5 cm, always in the direction I'm flying. I was right that $V$ can't cover that.

But my fake Leica was never late. I make each reading from the true position at row $i$ and hand it over at row $i$. Correcting it by 135 ms would be like buying a clock that's on time and still adding five minutes. It clicked when I realised I wasn't using the Leica dataset at all. I was making my own.

The marker offset follows the same rule. I left it out of the fake Leica, so it has to be out of the filter too. Otherwise I'd see an error of about 14 cm that doesn't exist.

### One line with five mistakes in it

My first attempt at the fake Leica was a single line, and almost everything about it was wrong:

- I passed in the whole 3×3 $V$. I only needed its diagonal, one number per axis.
- Those numbers are variances in m², and `rng.normal` wants a sigma in metres.
- I used the starting velocity for every reading, so the whole flight got the sitting-still noise.
- I made 200 readings a second. The real Leica gives about 20.
- I added the noise to the ground truth file's position.

The last one wouldn't have crashed. Integrating the true velocity the way my filter does ends up as much as 23 mm away from the position in the file, which is more than my Leica noise. The filter would have looked wrong when it wasn't. The true path has to be the one my perfect IMU agrees with.

### Starting $P$ at zero

I wasn't sure how to do any of this without a $P$, or if I could hold it constant. I can't, because $K$ is built from it. But I can *start* it at zero. In my own simulation I put the filter exactly on the truth, so it really does have no error at row 0. After that it doesn't know what noise I rolled, so $P$ has to grow from the first step.

### What the filter is allowed to know

I know the true velocity, attitude and biases in this simulation. The filter doesn't, so it can't touch them. The fake Leica's noise comes from the *true* speed, but the filter has to build its own $V$ from its *estimated* speed.

I'd also made the bias estimates without using them anywhere. I knew they went into $`F_x`$, but that only moves $P$. They also have to be subtracted from the readings where $q$ and $\mathbf{v}$ move. Without that, the filter would work out the bias and never use it.

### Lining up two clocks

I struggled to fit the Leica update into the loop. This was probably the biggest struggle of all. I tried to write a `while`, and I couldn't see how to match readings to steps without any times.

The row number *is* the clock. `sensor_rows[j]` says which row reading `j` was taken at, so all the loop has to ask is "am I at that row yet?" That only needs an `if`. I still got a few things wrong:

- I put `j += 1` in the `else`, which threw readings away before they arrived.
- I used the whole list of readings when I needed only number `j`, and I had the innovation backwards. It's the reading minus the prediction. If the Leica says I'm further ahead than I think, the correction has to push me forward.
- I didn't check that there were readings left, so it would have crashed after the last one. That check also has to come *first* in the `and`, or Python looks up the missing reading anyway.
- I compared with row $i$, when the position had already moved to row $i+1$.
- I updated after moving $\mathbf{p}$ and $\mathbf{v}$, but before moving $q$ and $P$, so the filter was in two places at once.

The last two don't crash. I come back to them [below](#a-nis-of-3-can-still-hide-a-mistake), because NIS hardly noticed.

### Fifty copies of the same flight

In my first version of the 50-run loop, I drew the noise once, above the loop. Every flight came out at exactly 2.964. Everything that uses `rng.normal` has to be redrawn for each flight, along with everything built from it.

I also tried to import NIS from [NIS.py](NIS.py). That's a finished list of the *real* flight's values, so I'd have been averaging the real flight 50 times.

### Side question: can I find the accelerometer bias before takeoff?

My filter starts with an accelerometer bias of zero, and that looked like a mistake to me. Why not average the accelerometer while the drone sits still, scale its direction to exactly 9.81, and subtract that? Whatever is left should be the bias.

I argued for this for a while. It only finds the part of the bias **along gravity**. Say the drone is level and the true bias is $(0.2,\ 0,\ 0.1)$:

| | x | y | z |
|---|---:|---:|---:|
| Average reading | 0.2 | 0 | 9.91 |
| Its direction × 9.81 | 0.198 | 0 | 9.808 |
| What's left | **0.002** | 0 | **0.102** |

The sideways 0.2 disappeared, because I got "down" from the same biased reading. I know gravity's size to the decimal. What I don't know is its direction *in the sensor's frame*. I have three readings and five unknowns, two for tilt and three for bias. Knowing that gravity is 9.81 long gives me one piece back.

I also said that I know the tilt error, since it's the repeatability divided by gravity. That's how big the error could be, not what it is. A ± can't be subtracted. It goes into $P$, and the filter works out the rest in flight. That's why the bias is a state in the first place.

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

## What's Next

- **NEES,** on the same simulated flights. I already save the true biases for it.
- **Put the marker offset back** in both the simulated Leica and the filter.
- **Start each flight a little wrong,** drawn from my real $`P_0`$. I don't trust my gyro bias there. I average nine seconds of readings and claim the result is good to about 0.0001 rad/s, using $\sigma^2/N$. It's 0.0013 rad/s from EuRoC's own estimate on one axis. That formula assumes every reading's noise is independent, and it might not be.
- **Fix the process noise on the real flight.** My filter measures the IMU noise while the drone sits still, but $Q$ still uses the smaller datasheet numbers. In a quick test on a copy, using the measured noise took the real NIS from 6.95 to 4.12. That fits what Monte Carlo is telling me, but it isn't in the repo yet.
- **Break it on purpose.** A shaking mount gives errors that depend on the last one. If adding that makes the simulation look like the real flight, I may have found another cause.

## Running It

```bash
pip install -r requirements.txt
python monte_carlo.py            # 50 flights, about 4 minutes
python monte_carlo_figures.py    # the same, then the two plots above
```

Change `range(50)` to `range(3)` for a quick look.

## Who Wrote What

I worked through this with Claude as a tutor, mostly through hints and questions. I wrote the first versions of the accelerometer, gyro and propagation loops, the Leica update and the 50-run loop, and Claude pointed out or fixed the mistakes described above. $`F_x`$, $`F_i`$, $`Q_i`$, the right Jacobian and the $V$ formula come from my real filter. Claude wrote the noise and bias generators, the simulated Leica, the covariance propagation and bias subtraction, and a few small helpers when I asked for them, plus `monte_carlo_figures.py`. It also ran the extra checks (the 400 flights, the 8-flight comparisons and the quick test with measured noise) and helped write this page.
