# Space-Debris

Mathematical modelling of physics principles involved in the simulation of space debris.

## Report.pdf

A report on some of the mathematical principles involved in the modelling of space debris.

## ode_rk4.py

A module defining a class which solve a system of ODEs using the fourth order Runge-Kutta method, in this case computing the time evolution of a population.

## gravity.py

A program that defines the class Gravity, which solves the system of 4 ODEs modelling the dynamics of space debris.

## cyclotron.py

A program that defines the class CyclotronRK4, which models the dynamics of a charged particle, in a magnetic field (cyclotron).

## run_gravity.py

A program that imports the gravity.py module and integrates the equation over 2 full periods for multiple cases.

## run_cyclotron.py

A program that integrates the proton equation using the class CyclotronRK4 defined in the module cyclotron.py andn generates a figure, seen in cyclotron.pdf, that models the trajectory of the proton inside the cyclotron.

## fit_high_atmosphere.py

A program that uses experimental data of atmospheric data at very high altitude, found in Data/AthmDensity.csv, to plot the athmospheric density against altitude. 