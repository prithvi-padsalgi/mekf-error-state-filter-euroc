# MEKF Error State Filter on EuRoC

## Motivation
My primary motivation for understanding the theory and implementing my own Kalman Filter began summer 2026 when I wanted to eventually develop
a model rocket capable of propulsively landing itself. Given vast amount of online resources out there.
however I wanted a deeper understanding of GNC and being swift wouldve worked against me in this situation. Thus, I chose to read a graduate level paper: Quaternion Kinematics for the Error-State Kalman Filter by Joan Solá to learn Kalman Filtering from first principles
and test it on real-world flight data from ETH EuRoC MAV Dataset.

Coincidently, although this project serves to one day be flown on my personal TVC, the Student Space Programs Laboratory (SSPL) organization at Penn State that I was a part of
had a payload project that needed a navigation system. So, currently I am in the process of making a flight capable variant of my MEKF on python into C that runs on a teensy 4.1
and uses GPS and baro sensors for measurement updates.

## Mathematical Background

## State Representation

## IMU Propagation

## Measurement Correction

## Filter Consistency (NIS)

## Results

## Future Work

## References
