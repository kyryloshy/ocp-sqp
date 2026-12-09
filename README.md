
# OCP-SQP

[Optimal Control Problem (OCP)](https://en.wikipedia.org/wiki/Optimal_control) formulation and [SQP](https://en.wikipedia.org/wiki/Sequential_quadratic_programming) solver for [OSQP](https://osqp.org), with a focus on real-time [Model Predictive Control (MPC)](https://en.wikipedia.org/wiki/Model_predictive_control).

This is an experimental library to test the possibilities / limitations of a higher order integration method (5-th Radau IIA) used for MPC.

## Details

This code implements a simple NLP formulation of an optimal control problem that could be used for MPC.

[5-th order three stage Radau IIA](https://en.wikipedia.org/wiki/List_of_Runge%E2%80%93Kutta_methods#Radau_IIA_methods) is used for [direct collocation](https://en.wikipedia.org/wiki/Collocation_method), with controls being constant between each timestep. The goal is to compare this with a simpler integration method, such as the [trapezoidal rule](https://en.wikipedia.org/wiki/Trapezoidal_rule_(differential_equations)). 

The formulation has a constant end time equal to `mesh size * delta time`, equivalent to a time horizon in MPC.

Theoretically, the library could be used to solve any optimal control problem, but it is intended to be used with MPC, where a good initial guess already exists.

There are a few MPC-targeting features, such as constraining `x0`, or propagating the current guess with respect to time.

Currently, the objective function is only a Lagrange term, without the additional Mayer cost function.

Additionally, there are no path constraints yet.


## Example

An example use is available in [src/main.cpp](src/main.cpp), which implements a basic block slide problem and optimizes it starting from a poor initial guess.

