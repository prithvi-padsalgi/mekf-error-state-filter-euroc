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

### Why a Four-Component Quaternion Has a Three-Component Attitude Error

## Filter Design

### Reference Frames and the Right-Multiplicative Error Convention

### The 18-Component Error State and the Fixed-Gravity Assumption

## EuRoC Data and Initialization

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
