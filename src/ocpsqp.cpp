
#include "ocpsqp.hpp"

//
// If x_k and u_k is the state and control at t_k,
// and Z_k,i are the intermediate nodes, i=1,2
// then the current guess curr_guess is structued as:
// [x_1 Z_1,1 Z_1,2 x_2 Z_2,1 Z_2,2 x_3 ...]
//
// If r_k,i is the integration residual error,
// then the constraints vector is structured as:
// [r_1,1 r_1,2 r_1,3 r_2,1 r_2,2 r_2,3 ...]
//


#define getstate(guess, pi, ri) ((guess) + (pi) * nstates * 3 + (ri) * nstates)
#define getcontrol(guess, pi, ri) ((guess) + offset_controls + (pi) * ncontrols)

#define stateindex(pi, ri) ((pi) * nstates * 3 + (ri) * nstates)
#define controlindex(pi, ri) (offset_controls + (pi) * ncontrols)


OCPSQP::OCPSQP(size_t nstates, size_t ncontrols, size_t meshsize)
	 : nstates(nstates), ncontrols(ncontrols), meshsize(meshsize)
{
	n_var = meshsize * (nstates * 3 + ncontrols) + nstates; // Extra add for x_0
	offset_controls = meshsize * nstates * 3 + nstates;

	for(size_t xi = 0; xi < nstates; xi++){
		state_l.push_back(0);
		state_u.push_back(0);
	}

	for(size_t ui = 0; ui < ncontrols; ui++){
		control_l.push_back(0);
		control_u.push_back(0);
	}
}

OCPSQP::~OCPSQP(){
	if(osqp_settings) OSQPSettings_free(osqp_settings);
	
	free(const_lookup);
	free(costhes_lookup);
	
	if(P_hes) free(P_hes->x);
	if(P_hes) free(P_hes->p);
	if(P_hes) free(P_hes->i);

	if(A_const) free(A_const->x);
	if(A_const) free(A_const->p);
	if(A_const) free(A_const->i);

	free(q_cost);
	free(l_const);
	free(u_const);
	free(nlp_l_const);
	free(nlp_u_const);
	free(const_eval);
	free(curr_guess);

	free(lg_d);
	free(lg_d2);

	free(mayer_d);
	free(mayer_d2);

	free(dx);
	free(dx2);
	
	if(P_hes) OSQPCscMatrix_free(P_hes);
	if(A_const) OSQPCscMatrix_free(A_const);

	free(osqp_solver);
}


void OCPSQP::constraints_init(){
	m_const = meshsize * nstates * 3 + n_var;
	const_eval = (OSQPFloat*)malloc(sizeof(OSQPFloat) * m_const);

	l_const = (OSQPFloat*)malloc(sizeof(OSQPFloat) * m_const);
	u_const = (OSQPFloat*)malloc(sizeof(OSQPFloat) * m_const);

	nlp_l_const = (OSQPFloat*)malloc(sizeof(OSQPFloat) * m_const);
	nlp_u_const = (OSQPFloat*)malloc(sizeof(OSQPFloat) * m_const);

	dx = (OSQPFloat*)malloc(sizeof(OSQPFloat) * (nstates * meshsize * 3 + nstates));
	dx2 = (OSQPFloat*)malloc(sizeof(OSQPFloat) * (nstates * meshsize * 3 * (nstates + ncontrols) + nstates * (nstates + ncontrols)));

	// Row-column
	std::vector<std::pair<size_t, size_t>> indexes;

	size_t ci = 0;
	
	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			for(size_t xi = 0; xi < nstates; xi++){
				// Zki
				indexes.push_back(std::pair<size_t, size_t>(ci, stateindex(pi, ri) + xi));

				// state[xi]
				indexes.push_back(std::pair<size_t, size_t>(ci, stateindex(pi, 0) + xi));

				for(size_t j = 1; j <= 3; j++){
					for(size_t xi2 = 0; xi2 < nstates; xi2++){
						indexes.push_back(std::pair<size_t, size_t>(ci, stateindex(pi, j) + xi2));
					}
					for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
						indexes.push_back(std::pair<size_t, size_t>(ci, controlindex(pi, j) + ui2));
					}
				}

				nlp_l_const[ci] = 0;
				nlp_u_const[ci] = 0;
				
				ci++;
			}
		}
	}

	n_integration_const = ci;
	
	for(size_t xi = 0; xi < nstates; xi++){
		indexes.push_back(std::pair<size_t, size_t>(ci, stateindex(0, 0) + xi));
		nlp_l_const[ci] = state_l[xi];
		nlp_u_const[ci] = state_u[xi];
		ci++;
	}
	
	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			for(size_t xi = 0; xi < nstates; xi++){
				indexes.push_back(std::pair<size_t, size_t>(ci, stateindex(pi, ri) + xi));
				nlp_l_const[ci] = state_l[xi];
				nlp_u_const[ci] = state_u[xi];
				ci++;
			}
		}
	}

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ui = 0; ui < ncontrols; ui++){
			indexes.push_back(std::pair<size_t, size_t>(ci, controlindex(pi, 0) + ui));
			nlp_l_const[ci] = control_l[ui];
			nlp_u_const[ci] = control_u[ui];
			ci++;
		}
	}

	size_t n = indexes.size();

	const_lookup = (size_t*)malloc(sizeof(size_t) * indexes.size());
	const_lookup_len = indexes.size();

	for(size_t i = 0; i < n; i++){
		const_lookup[i] = i;
	}

	std::vector<std::pair<size_t, size_t>> indexes_sorted;

	// Sort by column, row, and remove duplicates
	for(size_t i1 = 0; i1 < n; i1++){
		auto e1 = indexes[i1];
		size_t i2 = 0;

		if(i1 != 0){
			auto e2 = indexes_sorted[i2];
			while(i2 < indexes_sorted.size() && (e2.second < e1.second || (e2.second == e1.second && e2.first < e1.first))){
				i2++;
				if(i2 == indexes_sorted.size()) break;
				e2 = indexes_sorted[i2];
			}
		}

		// const_lookup[i1] = i2;

		if(i2 == indexes_sorted.size() || e1.first != indexes_sorted[i2].first || e1.second != indexes_sorted[i2].second){
			indexes_sorted.insert(indexes_sorted.begin() + i2, e1);
			for(size_t i = 0; i < n; i++){
				if(const_lookup[i] >= i2) const_lookup[i]++;
			}
			const_lookup[i1] = i2;			
		}else{
			const_lookup[i1] = i2;
		}
	}


	OSQPInt* const_p = (OSQPInt*)malloc(sizeof(OSQPInt) * (n_var + 1)); // const_p contains all columns + 1 end element equal to the number of elements
	OSQPInt* const_i = (OSQPInt*)malloc(sizeof(OSQPInt) * indexes_sorted.size());


	size_t i = 0;
	
	for(size_t col = 0; col < (size_t)n_var; col++){
		const_p[col] = i;
		while(i < indexes_sorted.size() && indexes_sorted[i].second == col){
			const_i[i] = indexes_sorted[i].first;
			i++;
		}
	}
	const_p[n_var] = i;

	OSQPFloat* A_const_x = (OSQPFloat*)malloc(sizeof(OSQPFloat) * indexes_sorted.size());

	A_const = OSQPCscMatrix_new(m_const, n_var, indexes_sorted.size(), A_const_x, const_i, const_p);
}



void OCPSQP::constraints_compute(){

	size_t ci = 0;

	OSQPFloat* state;
	OSQPFloat* Zki;

	dynamics(dx, getstate(curr_guess, 0, 0), getcontrol(curr_guess, 0, 0));

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			dynamics(dx + pi * nstates * 3 + ri * nstates, getstate(curr_guess, pi, ri), getcontrol(curr_guess, pi, ri));
		}
	}	
	

	OSQPFloat res = 0;

	for(size_t pi = 0; pi < meshsize; pi++){
		state = getstate(curr_guess, pi, 0);
		for(size_t ri = 1; ri <= 3; ri++){
			Zki = getstate(curr_guess, pi, ri);
			for(size_t xi = 0; xi < nstates; xi++){
				res = Zki[xi] - state[xi];
				for(size_t j = 1; j <= 3; j++){
					res -= delta_time * radau_A[ri-1][j-1] * dx[pi * nstates * 3 + j * nstates + xi];
				}
				const_eval[ci] = res;
				ci++;
			}
		}
	}	

	for(size_t xi = 0; xi < nstates; xi++){
		const_eval[ci] = getstate(curr_guess, 0, 0)[xi];
		ci++;
	}
	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			for(size_t xi = 0; xi < nstates; xi++){
				const_eval[ci] = getstate(curr_guess, pi, ri)[xi];
				ci++;
			}
		}
	}

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ui = 0; ui < ncontrols; ui++){
			const_eval[ci] = getcontrol(curr_guess, pi, 0)[ui];
			ci++;
		}
	}
}


void OCPSQP::constraints_linear_compute(){

	size_t ci = 0;

	for(size_t i = 0; i < const_lookup_len; i++){
		A_const->x[const_lookup[i]] = 0;
	}


	// List of derivatives (df/dx, df/du)
	// Structure:
	// [
	//   df1/dx1 df2/dx1 df3/dx1 ...
	//   ..
	//   df1/du1 df2/du1 df3/du1 ...
	//   ..
	// ]
	
	dynamics2(dx2, getstate(curr_guess, 0, 0), getcontrol(curr_guess, 0, 0));
	
	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			dynamics2(dx2 + pi * nstates * (nstates + ncontrols) * 3 + ri * nstates * (nstates + ncontrols), getstate(curr_guess, pi, ri), getcontrol(curr_guess, pi, ri));
		}
	}


	size_t nnz_i = 0;
	

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			for(size_t xi = 0; xi < nstates; xi++){
				// Zki
				A_const->x[const_lookup[nnz_i++]] += 1;
				
				// state[xi]
				A_const->x[const_lookup[nnz_i++]] += -(1);
				
				for(size_t j = 1; j <= 3; j++){
					size_t dx2_off = pi * nstates * (nstates + ncontrols) * 3 + j * nstates * (nstates + ncontrols);
					for(size_t xi2 = 0; xi2 < nstates; xi2++){
						// indexes.push_back(std::pair<size_t, size_t>(ci, stateindex(pi, j) + xi2));
						A_const->x[const_lookup[nnz_i++]] -= delta_time * radau_A[ri-1][j-1] * dx2[dx2_off + xi2 * nstates + xi];
					}
					for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
						A_const->x[const_lookup[nnz_i++]] -= delta_time * radau_A[ri-1][j-1] * dx2[dx2_off + (nstates + ui2) * nstates + xi];
					}
				}
				
				ci++;
			}
		}
	}


	for(size_t xi = 0; xi < nstates; xi++){
		A_const->x[const_lookup[nnz_i++]] = 1;
	}
	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			for(size_t xi = 0; xi < nstates; xi++){
				A_const->x[const_lookup[nnz_i++]] = 1;
			}
		}
		for(size_t ui = 0; ui < ncontrols; ui++){
			A_const->x[const_lookup[nnz_i++]] = 1;
		}
	}
	
}



void OCPSQP::constraints_bounds_compute(){
	for(size_t i = 0; i < (size_t)m_const; i++){
		l_const[i] = nlp_l_const[i] - const_eval[i] - relax;
		u_const[i] = nlp_u_const[i] - const_eval[i] + relax;
	}
}






OSQPFloat OCPSQP::cost_compute(){
	OSQPFloat total = 0;

	OSQPFloat radau_quad;

	for(size_t pi = 0; pi < meshsize; pi++){
		radau_quad = 0;
		for(size_t ri = 1; ri <= 3; ri++){
			radau_quad += radau_b[ri - 1] * lagrange_cost(getstate(curr_guess, pi, ri), getcontrol(curr_guess, pi, ri));
		}
		total += radau_quad * delta_time;
	}

	total += mayer_cost(getstate(curr_guess, 0, 0), getcontrol(curr_guess, 0, 0), getstate(curr_guess, meshsize-1, 3), getcontrol(curr_guess, meshsize-1, 3));

	return total;
}



void OCPSQP::cost_linear_init(){
	q_cost = (OSQPFloat*)malloc(sizeof(OSQPFloat) * n_var);
	lg_d = (OSQPFloat*)malloc(sizeof(OSQPFloat) * meshsize * (nstates + ncontrols) * 3);
	mayer_d = (OSQPFloat*)malloc(sizeof(OSQPFloat) * (nstates + ncontrols) * 2);
}


void OCPSQP::cost_linear_compute(){

	for(size_t i = 0; i < (size_t)n_var; i++){
		q_cost[i] = 0;
	}

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			lagrange_cost_deriv(lg_d + pi * (nstates + ncontrols) * 3 + (ri-1) * (nstates + ncontrols), getstate(curr_guess, pi, ri), getcontrol(curr_guess, pi, ri));
		}
	}

	mayer_cost_deriv(mayer_d, getstate(curr_guess, 0, 0), getcontrol(curr_guess, 0, 0), getstate(curr_guess, meshsize - 1, 3), getcontrol(curr_guess, meshsize-1, 3));

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			size_t off = pi * (nstates + ncontrols) * 3 + (ri - 1) * (nstates + ncontrols);
			for(size_t xi = 0; xi < nstates; xi++){
				q_cost[stateindex(pi, ri) + xi] += delta_time * radau_b[ri - 1] * lg_d[off + xi];
			}
			for(size_t ui = 0; ui < ncontrols; ui++){
				q_cost[controlindex(pi, ri) + ui] += delta_time * radau_b[ri - 1] * lg_d[off + nstates + ui];
			}
		}
	}

	for(size_t xi = 0; xi < nstates; xi++){
		q_cost[stateindex(0, 0) + xi] += mayer_d[xi];
		q_cost[stateindex(meshsize-1, 3) + xi] += mayer_d[nstates + ncontrols + xi];
	}
	for(size_t ui = 0; ui < ncontrols; ui++){
		q_cost[controlindex(0,0) + ui] += mayer_d[nstates + ui];
		q_cost[controlindex(meshsize-1, 3) + ui] += mayer_d[nstates * 2 + ncontrols + ui];
	}
}


void OCPSQP::cost_hessian_init(){

	lg_d2 = (OSQPFloat*)malloc(sizeof(OSQPFloat) * meshsize * 3 * (nstates + ncontrols) * (nstates + ncontrols));

	mayer_d2 = (OSQPFloat*)malloc(sizeof(OSQPFloat) * (nstates + ncontrols) * 2 * (nstates + ncontrols) * 2);

	std::vector<std::pair<size_t, size_t>> indexes;

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){

			for(size_t xi = 0; xi < nstates; xi++){
				for(size_t xi2 = 0; xi2 < nstates; xi2++){
					indexes.push_back(std::pair<size_t, size_t>(stateindex(pi, ri) + xi, stateindex(pi, ri) + xi2));
				}
				for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
					indexes.push_back(std::pair<size_t, size_t>(stateindex(pi, ri) + xi, controlindex(pi, ri) + ui2));					
				}
			}
			for(size_t ui = 0; ui < ncontrols; ui++){
				for(size_t xi2 = 0; xi2 < nstates; xi2++){
					indexes.push_back(std::pair<size_t, size_t>(controlindex(pi, ri) + ui, stateindex(pi, ri) + xi2));
				}
				for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
					indexes.push_back(std::pair<size_t, size_t>(controlindex(pi, ri) + ui, controlindex(pi, ri) + ui2));
				}
			}
			
		}
	}

	for(size_t xi = 0; xi < nstates; xi++){
		// q_cost[stateindex(0, 0) + xi] += mayer_d[xi];
		// q_cost[stateindex(meshsize-1, 3) + xi] += mayer_d[nstates + ncontrols + xi];

		for(size_t xi2 = 0; xi2 < nstates; xi2++){
			indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, stateindex(0,0) + xi2));
			indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, stateindex(meshsize-1,3) + xi2));

			indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, stateindex(0,0) + xi2));
			indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, stateindex(meshsize-1,3) + xi2));
		}

		for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
			indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, controlindex(0,0) + ui2));
			indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, controlindex(meshsize-1,3) + ui2));

			indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, controlindex(0,0) + ui2));
			indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, controlindex(meshsize-1,3) + ui2));
		}
	}
	for(size_t ui = 0; ui < ncontrols; ui++){
		// q_cost[controlindex(0,0) + ui] += mayer_d[nstates + ui];
		// q_cost[controlindex(meshsize-1, 3) + ui] += mayer_d[nstates * 2 + ncontrols + ui];
		
		for(size_t xi2 = 0; xi2 < nstates; xi2++){
			indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + ui, stateindex(0,0) + xi2));
			indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + ui, stateindex(meshsize-1,3) + xi2));

			indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, stateindex(0,0) + xi2));
			indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, stateindex(meshsize-1,3) + xi2));
		}

		for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
			indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + ui, controlindex(0,0) + ui2));
			indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + ui, controlindex(meshsize-1,3) + ui2));

			indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, controlindex(0,0) + ui2));
			indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, controlindex(meshsize-1,3) + ui2));
		}
	}
	

	size_t n = indexes.size();

	costhes_lookup = (size_t*)malloc(sizeof(size_t) * indexes.size());	
	costhes_lookup_len = indexes.size();

	for(size_t i = 0; i < n; i++){
		costhes_lookup[i] = i;
	}

	std::vector<std::pair<size_t, size_t>> indexes_sorted;

	for(size_t i = 0; i < n; i++){
		if(indexes[i].first > indexes[i].second){
			indexes[i].first = 0;
			indexes[i].second = 0;
			costhes_lookup[i] = (size_t)-1; // Indicate this index should not be used
		}
	}

	n = indexes.size();

	
	
	// Sort by column, row, and remove duplicates
	for(size_t i1 = 0; i1 < n; i1++){
		if(costhes_lookup[i1] == (size_t)-1) continue;

		auto e1 = indexes[i1];
		size_t i2 = 0;

		if(i1 != 0){
			auto e2 = indexes_sorted[i2];
			while(i2 < indexes_sorted.size() && (e2.second < e1.second || (e2.second == e1.second && e2.first < e1.first))){
				i2++;
				if(i2 == indexes_sorted.size()) break;
				e2 = indexes_sorted[i2];
			}
		}


		if(i2 == indexes_sorted.size() || e1.first != indexes_sorted[i2].first || e1.second != indexes_sorted[i2].second){
			indexes_sorted.insert(indexes_sorted.begin() + i2, e1);
			for(size_t i = 0; i < n; i++){
				if(costhes_lookup[i] == (size_t)-1) continue;
				if(costhes_lookup[i] >= i2) costhes_lookup[i]++;
			}
			costhes_lookup[i1] = i2;			
		}else{
			costhes_lookup[i1] = i2;
		}
	}



	OSQPInt* costhes_p = (OSQPInt*)malloc(sizeof(OSQPInt) * (n_var + 1)); // costhes_p contains all columns + 1 end element equal to the number of elements
	OSQPInt* costhes_i = (OSQPInt*)malloc(sizeof(OSQPInt) * indexes_sorted.size());


	size_t i = 0;
	
	for(size_t col = 0; col < (size_t)n_var; col++){
		costhes_p[col] = i;
		while(i < indexes_sorted.size() && indexes_sorted[i].second == col){
			costhes_i[i] = indexes_sorted[i].first;
			i++;
		}
	}
	costhes_p[n_var] = i;


	OSQPFloat* P_hes_x = (OSQPFloat*)malloc(sizeof(OSQPFloat) * indexes_sorted.size());

	P_hes = OSQPCscMatrix_new(n_var, n_var, indexes_sorted.size(), P_hes_x, costhes_i, costhes_p);
}


void OCPSQP::cost_hessian_compute(){

	for(size_t i = 0; i < costhes_lookup_len; i++){
		if(costhes_lookup[i] == (size_t)-1) continue;
		P_hes->x[costhes_lookup[i]] = 0;
	}

	size_t nv = nstates + ncontrols;

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			lagrange_cost_deriv2(lg_d2 + pi * 3 * nv * nv + (ri - 1) * nv * nv, getstate(curr_guess, pi, ri), getcontrol(curr_guess, pi, ri));
		}
	}

	mayer_cost_deriv2(mayer_d2, getstate(curr_guess, 0,0), getcontrol(curr_guess,0,0), getstate(curr_guess, meshsize-1,3), getcontrol(curr_guess,meshsize-1,3));


	size_t nnz_i = 0;

	for(size_t pi = 0; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			size_t lg_off = 3 * pi * nv * nv + (ri - 1) * nv * nv;

			for(size_t xi = 0; xi < nstates; xi++){
				for(size_t xi2 = 0; xi2 < nstates; xi2++){
					if(costhes_lookup[nnz_i++] == (size_t)-1) continue;
					P_hes->x[costhes_lookup[nnz_i]] += delta_time * radau_b[ri-1] * lg_d2[lg_off + xi2 * nv + xi];
				}
				for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
					if(costhes_lookup[nnz_i++] == (size_t)-1) continue;
					P_hes->x[costhes_lookup[nnz_i]] += delta_time * radau_b[ri-1] * lg_d2[lg_off + (nstates + ui2) * nv + xi];
				}
			}
			for(size_t ui = 0; ui < ncontrols; ui++){
				for(size_t xi2 = 0; xi2 < nstates; xi2++){
					if(costhes_lookup[nnz_i++] == (size_t)-1) continue;
					P_hes->x[costhes_lookup[nnz_i]] += delta_time * radau_b[ri-1] * lg_d2[lg_off + xi2 * nv + nstates + ui];
				}
				for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
					if(costhes_lookup[nnz_i++] == (size_t)-1) continue;
					P_hes->x[costhes_lookup[nnz_i]] += delta_time * radau_b[ri-1] * lg_d2[lg_off + (nstates + ui2) * nv + nstates + ui];
				}
			}
		}
	}


	// Mayer Row size
	size_t mr = (nstates + ncontrols) * 2;

	size_t x0_o = 0;
	size_t u0_o = mr * nstates;
	size_t xf_o = u0_o + mr * ncontrols;
	size_t uf_o = xf_o + mr * nstates;

	size_t m_x0 = 0;
	size_t m_u0 = nstates;
	size_t m_xf = nstates + ncontrols;
	size_t m_uf = nstates * 2 + ncontrols;

	for(size_t xi = 0; xi < nstates; xi++){
		// q_cost[stateindex(0, 0) + xi] += mayer_d[xi];
		// q_cost[stateindex(meshsize-1, 3) + xi] += mayer_d[nstates + ncontrols + xi];

		for(size_t xi2 = 0; xi2 < nstates; xi2++){
			// indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, stateindex(0,0) + xi2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[x0_o + mr * xi2 + m_x0 + xi];
			// indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, stateindex(meshsize-1,3) + xi2));

			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[xf_o + mr * xi2 + m_x0 + xi];

			// indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, stateindex(0,0) + xi2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[x0_o + mr * xi2 + m_xf + xi];
			// indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, stateindex(meshsize-1,3) + xi2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[xf_o + mr * xi2 + m_xf + xi];
		}

		for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
			// indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, controlindex(0,0) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[u0_o + mr * ui2 + m_x0 + xi];
			// indexes.push_back(std::pair<size_t, size_t>(stateindex(0,0) + xi, controlindex(meshsize-1,3) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[uf_o + mr * ui2 + m_x0 + xi];

			// indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, controlindex(0,0) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[u0_o + mr * ui2 + m_xf + xi];
			// indexes.push_back(std::pair<size_t, size_t>(stateindex(meshsize-1,3) + xi, controlindex(meshsize-1,3) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[uf_o + mr * ui2 + m_xf + xi];
		}
	}
	for(size_t ui = 0; ui < ncontrols; ui++){
		// q_cost[controlindex(0,0) + ui] += mayer_d[nstates + ui];
		// q_cost[controlindex(meshsize-1, 3) + ui] += mayer_d[nstates * 2 + ncontrols + ui];
		
		for(size_t xi2 = 0; xi2 < nstates; xi2++){
			// indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + xi, stateindex(0,0) + xi2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[x0_o + mr * xi2 + m_u0 + ui];
			// indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + xi, stateindex(meshsize-1,3) + xi2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[xf_o + mr * xi2 + m_u0 + ui];

			// indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, stateindex(0,0) + xi2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[x0_o + mr * xi2 + m_uf + ui];
			// indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, stateindex(meshsize-1,3) + xi2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[xf_o + mr * xi2 + m_uf + ui];
		}

		for(size_t ui2 = 0; ui2 < ncontrols; ui2++){
			// indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + ui, controlindex(0,0) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[u0_o + mr * ui2 + m_u0 + ui];
			// indexes.push_back(std::pair<size_t, size_t>(controlindex(0,0) + ui, controlindex(meshsize-1,3) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[uf_o + mr * ui2 + m_u0 + ui];

			// indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, controlindex(0,0) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[u0_o + mr * ui2 + m_uf + ui];
			// indexes.push_back(std::pair<size_t, size_t>(controlindex(meshsize-1,3) + ui, controlindex(meshsize-1,3) + ui2));
			if(costhes_lookup[nnz_i++] != (size_t)-1)
			P_hes->x[costhes_lookup[nnz_i]] += mayer_d2[uf_o + mr * ui2 + m_uf + ui];
		}
	}
}


void OCPSQP::osqp_settings_init(){
	osqp_settings = OSQPSettings_new();
}

void OCPSQP::osqp_init(){
	osqp_exitflag = osqp_setup(&osqp_solver, P_hes, q_cost, A_const, l_const, u_const, m_const, n_var, osqp_settings);
}

void OCPSQP::osqp_update(){
	osqp_update_data_vec(osqp_solver, q_cost, l_const, u_const);
	// for(size_t i = 0; i < A_const->nzmax; i++){
	// 	std::cout << A_const->x[i] << std::endl;
	// }
	osqp_update_data_mat(osqp_solver, P_hes->x, OSQP_NULL, P_hes->nzmax, A_const->x, OSQP_NULL, A_const->nzmax);
}

void OCPSQP::osqp_solve_curr(){
	osqp_exitflag = osqp_solve(osqp_solver);
}


void OCPSQP::nlp_init(){
	curr_guess = (OSQPFloat*)malloc(sizeof(OSQPFloat) * n_var);
	for(size_t i = 0; i < (size_t)n_var; i++)
		curr_guess[i] = 0.0;

	constraints_init();

	cost_linear_init();
	cost_hessian_init();

	constraints_bounds_compute();
}



void OCPSQP::nlp_x0_set(OSQPFloat* x0){
	for(size_t xi = 0; xi < nstates; xi++){
		nlp_l_const[n_integration_const + xi] = x0[xi];
		nlp_u_const[n_integration_const + xi] = x0[xi];
	}
}

void OCPSQP::nlp_xf_set(OSQPFloat* xf){
	for(size_t xi = 0; xi < nstates; xi++){
		nlp_l_const[n_integration_const + stateindex(meshsize - 1, 3) + xi] = xf[xi];
		nlp_u_const[n_integration_const + stateindex(meshsize - 1, 3) + xi] = xf[xi];
	}
}



void OCPSQP::qp_iter_setup(){
	cost_linear_compute();
	cost_hessian_compute();

	constraints_compute();
	constraints_linear_compute();

	constraints_bounds_compute();
}


void OCPSQP::mpc_qp_step(){
	qp_iter_setup();

	osqp_update();
	osqp_solve_curr();

	if(osqp_exitflag != 0) return;

	for(size_t i = 0; i < (size_t)n_var; i++){
		curr_guess[i] += sqp_step * osqp_solver->solution->x[i];
	}
}


void OCPSQP::mpc_iter(OSQPFloat* x0){
	nlp_x0_set(x0);
	for(size_t sqp_i = 0; sqp_i < n_sqp; sqp_i++){
		mpc_qp_step();
	}
}

void OCPSQP::mpc_propagate_guess(){
	for(size_t xi = 0; xi < nstates; xi++){
		getstate(curr_guess, 0, 0)[xi] = getstate(curr_guess, 1, 0)[xi];
	}
	
	for(size_t pi = 1; pi < meshsize; pi++){
		for(size_t ri = 1; ri <= 3; ri++){
			for(size_t xi = 0; xi < nstates; xi++){
				getstate(curr_guess, pi-1, ri)[xi] = getstate(curr_guess, pi, ri)[xi];
			}
		}
		for(size_t ui = 0; ui < ncontrols; ui++){
			getcontrol(curr_guess, pi-1, 0)[ui] = getcontrol(curr_guess, pi, 0)[ui];
		}
	}
}


OSQPFloat* OCPSQP::mpc_get_control(){
	return getcontrol(curr_guess, 0, 0);
}


