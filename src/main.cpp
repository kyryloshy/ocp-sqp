
#include "ocpsqp.hpp"

//
// Constant time block slide optimal control problem
// Minimizing the square of the force
//
// The states are [x, v], where x is position, and v is velocity
// The controls are [u], where u is the force to be applied
//
// The dynamics are:
// x' = v, v' = u
// 
// With the Lagrange cost term:
// u^2
//
// And the constraints:
// x(t0) = 0, v(t0) = 0
// x(tf) = 1, v(tf) = 0
// 


void dynamics(OSQPFloat* dx, OSQPFloat* x, OSQPFloat* u){
	dx[0] = x[1];
	dx[1] = u[0];
}


void dynamics2(OSQPFloat* dx2, OSQPFloat* x, OSQPFloat* u){
	dx2[0] = 0;
	dx2[1] = 0;
	dx2[2] = 1;
	dx2[3] = 0;
	dx2[4] = 0;
	dx2[5] = 1;
}


OSQPFloat lagrange_cost(OSQPFloat* x, OSQPFloat* u){
	return u[0] * u[0];
}

void lagrange_cost_deriv(OSQPFloat* d, OSQPFloat* x, OSQPFloat* u){
	d[0] = 0;
	d[1] = 0;
	d[2] = 2 * u[0];
}

void lagrange_cost_deriv2(OSQPFloat* d2, OSQPFloat* x, OSQPFloat* u){
	d2[0] = 0;
	d2[1] = 0;
	d2[2] = 0;
	d2[3] = 0;
	d2[4] = 0;
	d2[5] = 0;
	d2[6] = 0;
	d2[7] = 0;
	d2[8] = 2;
}

OSQPFloat mayer_cost(OSQPFloat* x0, OSQPFloat* u0, OSQPFloat* xf, OSQPFloat* uf){
	return 0;
}


void mayer_cost_deriv(OSQPFloat* d, OSQPFloat* x0, OSQPFloat* u0, OSQPFloat* xf, OSQPFloat* uf){
	
}

void mayer_cost_deriv2(OSQPFloat* d2, OSQPFloat* x0, OSQPFloat* u0, OSQPFloat* xf, OSQPFloat* uf){
	
}



int main(){

	OCPSQP mpc{2, 1, 20};

	mpc.state_l = {-5, -10};
	mpc.state_u = {10, 10};
	mpc.control_l = {-100};
	mpc.control_u = {100};

	mpc.delta_time = 0.05;

	mpc.sqp_step = 0.05;
	mpc.n_sqp = 1;

	mpc.osqp_settings_init();
	
	mpc.osqp_settings->verbose = false;

	std::cout << "NLP init" << std::endl;
	
	mpc.nlp_init();
	
	std::cout << "OSQP init" << std::endl;

	mpc.osqp_init();

	OSQPFloat x0[] = {0, 0};
	OSQPFloat xf[] = {5, 0};

	std::cout << "x0 and xf set" << std::endl;
	
	mpc.nlp_x0_set(x0);
	mpc.nlp_xf_set(xf);
	

	for(size_t i = 0; i < 100; i++){
		mpc.mpc_iter(x0);
		std::cout << "Objective: " << mpc.cost_compute() << std::endl;
	}
	std::cout << std::endl;

	mpc.constraints_compute();

	std::cout << "Optimized states / controls:" << std::endl;
	
	for(size_t pi = 0; pi < mpc.meshsize; pi++){
		for(size_t xi = 0; xi < mpc.nstates; xi++){
			std::cout << mpc.curr_guess[pi * mpc.nstates * 3 + xi] << " ";
		}
		std::cout << std::endl;
		for(size_t ui = 0; ui < mpc.ncontrols; ui++){
			std::cout << mpc.curr_guess[mpc.nstates * (3 * mpc.meshsize + 1) + pi * mpc.ncontrols + ui] << " ";
		}
		std::cout << std::endl << std::endl;
	}


	OSQPFloat* u = mpc.mpc_get_control();
	std::cout << "Force at t0: u(t0) = " << u[0] << std::endl;

	mpc.mpc_propagate_guess();
}

