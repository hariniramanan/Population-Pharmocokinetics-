# Population-Pharmocokinetics using Stan
Mathematical modelling of drug concentration across various patients. A blog like rep for someone who is not a statistician to learn the statistician way. 

In my roadmap to apply Pharmacokinetic/Pharmacodynamic Models to Physics Informed Nueral Networks, I first had to understand what PK/PD models were. I'm recently inspired by Dr. Danielle Navarro's way of note taking in her blogs (https://blog.djnavarro.net/#category=Pharmacometrics) that becomes a lesson for the viewer and herself, so I'd like to present my work similarly. 

After understanding ODEs arising from PK/PDs, exact parameters, like Cmax (maximum concentration in blood plasma), and Half Life of a drug, are found by fitting data into models. The most common method is NONMEM (NONlinear Mixed Effects Modeling), but I am going to model using Stan in R. 

Ordinary PK estimates one set of parameters, while PopPK estimates a population distribution plus each subject’s deviation from it. In Stan, that becomes a hierarchical Bayesian model.

The population distribution considers that every person has their own PK parametrs, and those parameters come from a population distribution.

## Oral ODE Equations
Stan estimates:

Typical population values: tvCL, tvV, tvKa
Between-subject variability: omega_CL, omega_V, omega_Ka
Individual subject values
Residual unexplained error: sigma

Start with the simplest oral one-compartment model

1. For oral dosing with first-order absorption:
  dA_gut/dt = -Ka * A_gut
  dA_central/dt = Ka * A_gut - (CL / V) * A_central
  C = A_central / V

2.  Elimination rate constant
  ke = CL / V
Where:
ke = elimination rate constant
CL = clearance
V = volume of distribution

3. Oral one-compartment concentration equation
  C(t) = (Dose * Ka / (V * (Ka - ke))) * (exp(-ke * t) - exp(-Ka * t))

4. For oral two-compartment PK with first-order absorption, the analytical equation is a sum of three exponentials:
  C(t) = A * exp(-alpha * t) + B * exp(-beta * t) + C_abs * exp(-Ka * t)
  C(t) = (F * Dose * Ka / Vc) *
[
  ((k21 - alpha) / ((Ka - alpha) * (beta - alpha))) * exp(-alpha * t)
+ ((k21 - beta) / ((Ka - beta) * (alpha - beta))) * exp(-beta * t)
+ ((k21 - Ka) / ((alpha - Ka) * (beta - Ka))) * exp(-Ka * t)

]

alpha = 0.5 * [(k10 + k12 + k21) + sqrt((k10 + k12 + k21)^2 - 4 * k10 * k21)]
beta = 0.5 * [(k10 + k12 + k21) - sqrt((k10 + k12 + k21)^2 - 4 * k10 * k21)]

The ODE form:
dA_gut/dt = -Ka * A_gut

dA_central/dt = Ka * A_gut - k10 * A_central - k12 * A_central + k21 * A_peripheral

dA_peripheral/dt = k12 * A_central - k21 * A_peripheral

C = A_central / Vc

With clearance terms:
k10 = CL / Vc
k12 = Q / Vc
k21 = Q / Vp

The two-compartment oral equation has three exponential terms: C(t) = term for absorption + term for distribution + term for elimination
or C(t) = A * exp(-alpha * t) + B * exp(-beta * t) + C_abs * exp(-Ka * t)


There are much more parameters that are derived from other parameters, but we can observe them as we apply them. 

I will initially model a one-compartmental model to make things simple to understand. Later folders will contain two-compartment, which is what I actually want to work with. Therefore we assume bolus intravenous administration.

At time zero the entire dose goes straight into systemic circulation.

What we know now is D, dose in mlligrams, and Volume of distribution, Vd. C(t) at t=0, *C(O)=D/Vd* .That’s the only thing we need to consider on the absorption (or “influx”) side.

On the elimination side, one of the simplest models assumes that the body is able to “clear” a fixed volume of blood of the drug per unit time. If this clearance rate is constant, some constant proportion 
 of the current drug concentration will be eliminated during each such time interval. Expressed as a differential equation this gives us:

*dC/dt = -k * C*  and the solution is C(t) = C0 * exp(-ke * t)

## Statistics 
Assume independently and normally distributed errors, taking discrete set of time points, t1,t2,t3,...tn and discrete set of known drug concentrations, c1,c2,c3,...cn. Model is expressed as:

Rate of change of concentration = -k times current concentration
**C(t) = C0 * exp(-k * t)**

We have 3 unknowns: elimination rate constant parameter k, and scale parameter sigma, as well as initial concentration c0. The volume of the volume of systemic distribution is likely an estimate based on the assumption that blood volume is about 7-8% of body mass. Allowing the model to have a prior over the true value of Vd allows the model to infer the value of c0 from the data. 

The rep here contains the following:
- Stan implementation, One Compartment Model
- Two Compartment Model



