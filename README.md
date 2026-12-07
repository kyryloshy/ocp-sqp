
# MPCNLP

Model Predictive Control Non-linear Problem formulation for OSQP.

This is an experimental library to test the possibilities / limitations of a higher order integration method (5-th Radau IIA) used for MPC.

## Details

This code implements a simple NLP formulation of an optimal control problem that could be used for MPC.

[5-th order three stage Radau IIA](https://en.wikipedia.org/wiki/List_of_Runge%E2%80%93Kutta_methods#Radau_IIA_methods) is implemented here.

The formulation has a constant end time equal to `mesh size * delta time`.

Currently, the objective function is only a Lagrange term, without the additional Mayer cost function.

Additionally, there are no path constraints yet.


