# MSc Mathematical Engineering, Quantitative Finance (Politecnico di Milano)

Notes, code and projects from my MSc in Mathematical Engineering, track Quantitative Finance,
at Politecnico di Milano (2023–2025), a double degree with CentraleSupélec.

<p align="center">
    <img src="./polimi.jpg" alt="Politecnico di Milano" width="800"/>
</p>

What's in this repository: my own handwritten notes and summaries, exercise and lab code (R, MATLAB,
Python, C++), and course projects. Lecture slides, official exam solutions and other teaching material
belong to their authors and are not included, except slides I annotated myself.

## Courses

| Course | Content | Main tools |
|:--|:--|:--|
| [Algorithms and Parallel Computing](Courses/Algorithms%20and%20Parallel%20Computing%20(C++)) | OOP in C++, STL, smart pointers, MPI; exercises, labs and two graded assignments (power-iteration eigenvalue solvers, CNN layers from scratch) | C++, CMake, MPI |
| [Artificial Neural Networks and Deep Learning](Courses/Artificial%20Neural%20Networks%20and%20Deep%20Learning) | Feed-forward networks, CNNs, transfer learning, segmentation, autoencoders and GANs; annotated notes; two Kaggle homeworks in separate repositories | Python, TensorFlow/Keras |
| [Machine Learning](Courses/Machine%20Learning) | Supervised learning, kernels, SVMs, learning theory, Markov decision processes (annotated notes) | — |
| [Non Parametric Statistics](Courses/Non%20Parametric%20Statistics) | Permutation tests, bootstrap, depth measures, splines and GAMs, survival analysis, conformal prediction, robust statistics; exam answers | R |
| [Insurance and Econometrics](Courses/Insurance%20and%20Econometrics) | Life and non-life insurance proofs, annotated econometrics exercises; the Solvency II project has [its own repository](https://github.com/NoeDebrois/Solvency-II-SCR-Project) | — |
| [Mathematical Finance II](Courses/Mathematical%20Finance%20II) | Local volatility model project | MATLAB |
| [Model Identification & Data Analysis 1](Courses/Model%20Identification%20%26%20Data%20Analysis%201) | Stationary processes, spectral analysis, ARMA identification (handwritten notes) | — |
| [Model Identification & Data Analysis 2](Courses/Model%20Identification%20%26%20Data%20Analysis%202) | State-space models, system identification | MATLAB, Simulink |
| [Stochastic Differential Equations](Courses/Stochastic%20Differential%20Equation) | Stochastic processes, Itô calculus, proofs for the exam | — |
| [Stochastic Dynamical Models](Courses/Stochastic%20Dynamical%20Models) | Exercise sessions, Lévy processes, cheat sheet | — |
| [Reaction Diffusion Equations](Courses/Reaction%20Diffusion%20Equations) | Elliptic regularity, reaction–diffusion PDEs (notes) | — |
| [Real and Functional Analysis](Courses/Real%20and%20Functional%20Analysis) | Measure theory and functional analysis (notes and proofs) | — |
| [Communication & Argumentation](Courses/Communication%20%26%20Argumentation) | Course notes | — |

## Related repositories

- [Computational_Mathematics](https://github.com/NoeDebrois/Computational_Mathematics): Computational Finance course
  (lectures and MATLAB labs), with the Portfolio Management and Energy Commodities projects.
- [Levy-Option-Pricing-Matlab](https://github.com/NoeDebrois/Levy-Option-Pricing-Matlab): MATLAB option pricing library
  (Carr–Madan FFT, CONV, Monte Carlo, PDE/PIDE under Black–Scholes, Merton, Kou, VG and NIG), validated against closed
  forms, built during the Computational Finance course.
- [CDS-Bootstrap-Matlab](https://github.com/NoeDebrois/CDS-Bootstrap-Matlab): discount curve and CDS survival-curve
  bootstrap (with and without accrual, Jarrow–Turnbull), Financial Engineering course.
- [Credit-Derivatives-Statistical-Arbitrage](https://github.com/NoeDebrois/Credit-Derivatives-Statistical-Arbitrage): prototype
  of credit pairs trading (iTraxx Crossover vs iBoxx HY, iTraxx Main vs EURO STOXX 50: cointegration, Kalman filter,
  regime switching), built on the side of my MSc thesis.
- [Solvency-II-SCR-Project](https://github.com/NoeDebrois/Solvency-II-SCR-Project): Basic SCR of a unit-linked
  life policy under Solvency II (Python Monte Carlo and Excel), Insurance and Econometrics course project.
- [Climate-Change-Nonparametric-Statistics](https://github.com/NoeDebrois/Climate-Change-Nonparametric-Statistics):
  non-parametric study of climate change on 1,315 weather stations (permutation tests, adjusted p-value maps,
  conformal prediction, extreme events).
- [Blood-Cell-Classification-CNN](https://github.com/NoeDebrois/Blood-Cell-Classification-CNN): blood cell image
  classification with transfer learning and fine-tuning (MobileNetV3, InceptionResNetV2, EfficientNetV2), Grad-CAM;
  homework 1 of the deep learning course (0.88 accuracy on the hidden Kaggle test set).
- [Mars-Terrain-Segmentation](https://github.com/NoeDebrois/Mars-Terrain-Segmentation): semantic segmentation of Mars
  terrain trained from scratch (U-Net with deep supervision, HRNet-OCR); homework 2 of the deep learning course
  (0.688 mean IoU on the hidden Kaggle test set).
