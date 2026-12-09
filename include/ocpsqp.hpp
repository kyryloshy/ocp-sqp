
#ifndef MPCNLP_HPP
#define MPCNLP_HPP

#include <stdlib.h>
#include <osqp/osqp.h>
#include <cmath>
#include <vector>

#include <iostream>


class OCPSQP{
public:

size_t nstates = 0;
size_t ncontrols = 0;
size_t meshsize = 0;

size_t offset_controls = 0;

OSQPFloat delta_time = 0.1;

std::vector<OSQPFloat> state_l;
std::vector<OSQPFloat> state_u;
std::vector<OSQPFloat> control_l;
std::vector<OSQPFloat> control_u;


size_t n_sqp = 2;
OSQPFloat sqp_step = 0.4;

OSQPFloat relax = 1e-4;

size_t const_lookup_len = 0;
size_t* const_lookup = NULL;

size_t costhes_lookup_len = 0;
size_t* costhes_lookup = NULL;


size_t n_integration_const; // Number of integration constraints (computed at constraints_init() )


OSQPCscMatrix* P_hes = NULL; // OSQP upper triangular hessian
OSQPCscMatrix* A_const = NULL; // OSQP constraints matrix

OSQPFloat* q_cost = NULL; // OSQP q linear cost term

OSQPFloat* l_const = NULL; // OSQP lower bound for constraints
OSQPFloat* u_const = NULL; // OSQP upper bound for constraints

OSQPInt m_const = 0; // OSQP number of constraints
OSQPInt n_var = 0; // OSQP number of variables


OSQPFloat* nlp_l_const = NULL; // NLP constraints lower bound
OSQPFloat* nlp_u_const = NULL; // NLP constraints upper bound


OSQPFloat* const_eval = NULL;

OSQPFloat* curr_guess = NULL;

OSQPFloat* lg_d = NULL; // Lagrangian derivatives vector (pre-allocated once)
OSQPFloat* lg_d2 = NULL; // Lagrangian second derivatives matrix (pre-allocated once)

//
// mayer_d format:
//  [df/dx0 df/du0 df/dxf df/duf]
//
OSQPFloat* mayer_d = NULL; // Mayer derivatives vector (pre-allocated once)

//
// mayer_d2 format:
//  d/dx0 [df/dx0 df/du0 df/dxf df/duf]
//  d/du0 [df/dx0 df/du0 df/dxf df/duf]
//  ...
//
OSQPFloat* mayer_d2 = NULL; // Mayer second derivatives list (pre-allocated once)

OSQPFloat* dx = NULL; // Dynamics vector (pre-allocated)
OSQPFloat* dx2 = NULL; // Dynamics derivatives matrix (pre-allocated)


OSQPFloat radau_A[3][3] = {
    {
        (88.0f - 7.0f * std::sqrt(6.0f)) / 360.0f,
        (296.0f - 169.0f * std::sqrt(6.0f)) / 1800.0f,
        (-2.0f + 3.0f * std::sqrt(6.0f)) / 225.0f
    },
    {
        (296.0f + 169.0f * std::sqrt(6.0f)) / 1800.0f,
        (88.0f + 7.0f * std::sqrt(6.0f)) / 360.0f,
        (-2.0f - 3.0f * std::sqrt(6.0f)) / 225.0f
    },
    {
        (16.0f - std::sqrt(6.0f)) / 36.0f,
        (16.0f + std::sqrt(6.0f)) / 36.0f,
        1.0f / 9.0f
    }
};

OSQPFloat radau_c[3] = {
    (4.0f - std::sqrt(6.0f)) / 10.0f,
    (4.0f + std::sqrt(6.0f)) / 10.0f,
    1.0f
};

OSQPFloat radau_b[3] = {
    (16.0f - std::sqrt(6.0f)) / 36.0f,
    (16.0f + std::sqrt(6.0f)) / 36.0f,
    1.0f / 9.0f
};


	OCPSQP(size_t nstates, size_t ncontrols, size_t meshsize);

	~OCPSQP();

	void nlp_init();

	void cost_hessian_init();
	void cost_hessian_compute();

	void cost_linear_init();
	void cost_linear_compute();

	OSQPFloat cost_compute();

	void constraints_init();
	void constraints_compute();
	void constraints_linear_compute();

	void constraints_bounds_compute();


OSQPSettings* osqp_settings = NULL;
OSQPSolver* osqp_solver = NULL;

OSQPInt osqp_exitflag = 0;

	void osqp_settings_init();
	void osqp_init();
	void osqp_update();
	void osqp_solve_curr();

	void qp_iter_setup();

	void nlp_x0_set(OSQPFloat* x0);
	void nlp_xf_set(OSQPFloat* xf);

	void mpc_qp_step();
	void mpc_iter(OSQPFloat* x0);
	void mpc_propagate_guess();
	OSQPFloat* mpc_get_control();
	
};



void dynamics(OSQPFloat* dx, OSQPFloat* x, OSQPFloat* u);
void dynamics2(OSQPFloat* dx2, OSQPFloat* x, OSQPFloat* u);


OSQPFloat lagrange_cost(OSQPFloat* x, OSQPFloat* u);
OSQPFloat mayer_cost(OSQPFloat* x0, OSQPFloat* u0, OSQPFloat* xf, OSQPFloat* uf);

void lagrange_cost_deriv(OSQPFloat* deriv, OSQPFloat* x, OSQPFloat* u);
void lagrange_cost_deriv2(OSQPFloat* deriv, OSQPFloat* x, OSQPFloat* u);

void mayer_cost_deriv(OSQPFloat* deriv, OSQPFloat* x0, OSQPFloat* u0, OSQPFloat* xf, OSQPFloat* uf);
void mayer_cost_deriv2(OSQPFloat* deriv, OSQPFloat* x0, OSQPFloat* u0, OSQPFloat* xf, OSQPFloat* uf);


#endif


