function [k,v] = pqrGeneralized(E,A,B,Q,R,Nxx,Nxu,Nuu,degree,solver,...
                                verbose,lqrMethod,S)
%pqrGeneralized Albrecht's approximation to a generalized PQR problem
%   A descriptor polynomial system is provided in Kronecker product form
%
%     E\dot{x} = A*x + B*u + Nxx{2}*kron(x,x) + Nxx{3}*kron(kron(x,x),x) + ...
%                          + sum_{a,b} Nxu{a,b}*kron(x^(a),u^(b))
%                          + Nuu{2}*kron(u,u) + Nuu{3}*kron(kron(u,u),u) + ...
%
%   with a nonsingular mass matrix E and the polynomial running cost
%
%     \ell(x,u) = Q{2}*kron(x,x) + Q{3}*kron(kron(x,x),x) + ...
%               + R{2}*kron(u,u) + R{3}*kron(kron(u,u),u) + ...
%               + sum_{a,b} S{a,b}*kron(x^(a),u^(b)),
%
%   which reduces to x'*Q*x + u'*R*u when Q and R are matrices.
%
%   This function returns an approximation to the HJB equations for computing
%   the optimal feedback control up to "degree".  The output is a polynomial
%   approximation to the value function v and the feedback control k.
%   Generally,
%
%    v(x) = v2*kron(x,x) + ...
%           v3*kron(kron(x,x),x) + ...
%           v4*kron(kron(kron(x,x),x),x) + ...
%    and
%
%    k(x) = k1*x + ...
%           k2*kron(x,x) + ...
%           k3*kron(kron(x,x),x) + ...
%
%   The elements of v and k are returned in a cell array:
%    v{2} = v2, v{3} = v3, etc.   and   k{1} = k1, k{2} = k2, etc.
%
%   These satisfy the HJB equation
%
%     v_x(x) f(x,k(x)) + \ell(x,k(x)) = 0
%
%   for every monomial of degree 2,...,degree+1, and the stationarity condition
%
%     v_x(x) f_u(x,k(x)) + \ell_u(x,k(x)) = 0
%
%   for every monomial of degree 1,...,degree.  These residuals can be
%   checked with hjbResidualCoefficients and controlResidualCoefficients.
%
%   Usage:  [k,v] = pqrGeneralized(E,A,B,Q,R,Nxx,Nxu,Nuu,degree,solver,...
%                                  verbose,lqrMethod,S);
%
%   Inputs:
%     E
%        mass matrix of size [n,n], or [] for the identity
%     A
%        system matrix of size [n,n]
%     B
%        control inputs matrix of size [n,m], (E\A,E\B) is a stabilizable pair
%     Q
%        state cost: a symmetric, positive-semidefinite matrix of size [n,n],
%        or a cell array (or struct with fields Q2, Q3, ...) of polynomial
%        terms:  Q{1} is unused, Q{2} is [n,n] or [1,n^2], Q{d} is [1,n^d]
%     R
%        control cost: a symmetric, positive-definite matrix of size [m,m],
%        or a cell array (or struct with fields R2, R3, ...) of polynomial
%        terms:  R{1} is unused, R{2} is [m,m] or [1,m^2] (required and
%        positive definite), R{d} is [1,m^d]
%     Nxx
%        (optional) a cell array of polynomial state terms:
%        Nxx{1} is unused, Nxx{d} is of size [n,n^d].
%        A single matrix is taken as Nxx{2}.  Use [] if absent.
%     Nxu
%        (optional) state-control terms.  A row cell array {Nxu{1},Nxu{2},...}
%        has Nxu{a} of size [n,n^a*m] multiplying kron(x^(a),u), as in
%        pqrBilinear.  A 2-D cell array (more than one row) has Nxu{a,b} of
%        size [n,n^a*m^b] multiplying kron(x^(a),u^(b)), a,b >= 1.  A struct
%        with fields Nxu1_2, ... is also accepted (see pqrNormalizeSystem).
%        A single matrix is taken as Nxu{1,1}.  Use [] if absent.
%     Nuu
%        (optional) a cell array of polynomial control terms:
%        Nuu{1} is unused, Nuu{d} is of size [n,m^d].
%        A single matrix is taken as Nuu{2}.  Use [] if absent.
%     degree
%        (optional) the degree of the computed control law.  The default is
%        the highest total degree in Nxx, Nxu and Nuu (at least 2).
%     solver
%        (optional) the linear solver for the Kronecker sum systems, passed
%        to KroneckerSumSolver (KroneckerTools):
%        'default'           (default) 'spectral', falling back to
%                            'bartels-stewart' if the residual is too large
%        'dense'             assemble the matrix and use backslash
%        'bartels-stewart'   N-way Bartels-Stewart algorithm
%        'tensor-recursive'  the recursive solver of Chen and Kressner
%        'spectral'          diagonalize (A+B*k{1})', with the same
%                            residual check and fallback
%     verbose
%        (optional) print computational times for each degree (default false)
%     lqrMethod
%        (optional) how the degree 1 (LQR) problem is solved, passed to
%        solveLQR:
%        'default'  (default) Matlab's lqr if it is available, else 'schur'
%        'lqr'      Matlab's lqr (Control System Toolbox)
%        'care'     Matlab's care (Control System Toolbox)
%        'schur'    ordered Schur form of the Hamiltonian, no toolbox needed
%     S
%        (optional) cross terms in the running cost: an [n,m] matrix N meaning
%        2*x'*N*u (as in lqr), or a cell array (or struct with fields S1_1,
%        S2_1, ...) with S{a,b} of size [1,n^a*m^b] multiplying
%        kron(x^(a),u^(b)).  S{1,1} may also be an [n,m] matrix meaning
%        2*x'*S{1,1}*u.  See pqrNormalizeCost.
%
%   Outputs:
%     k
%        a cell array of the polynomial feedback terms
%        term k{l} is of size [m,n^l], l=1,...,degree
%     v
%        a cell array of the value function terms
%        term v{l+1} is of size [1,n^(l+1)], l=1,...,degree (v{1} = [])
%
%   The feedback and value function can be evaluated with kronPolyEval:
%     u = kronPolyEval(k,x,degree);   J = kronPolyEval(v,x,degree+1);
%
%   Algorithm (for each d = 2,...,degree, with p = d+1):
%     1. form the closed-loop right hand side F from k{1},...,k{d-1}
%        (closedLoopCoefficients) and the gradients G{j} of v{j}, j <= d;
%     2. assemble the degree-p HJB right-hand side from the terms
%        G{j}'*F{p-j+1}, 2 <= j <= d, and the degree-p coefficient of
%        \ell(x,k(x)) (runningCostCoefficients).  All terms that involve the
%        unknown k{d} multiply the degree-1 feedback law, which k{1}
%        satisfies, so k{d} is not needed to compute v{p};
%        With a mass matrix, F is formed from the terms as given (no inv(E))
%        and G{j} stands for E^{-T} times the gradient of v{j};
%     3. symmetrize the right-hand side and solve the p-way Lyapunov system
%        with (E\(A+B*k{1}))' for v{p} (solveKroneckerSum with E', which
%        uses the generalized eigenproblem and never forms E\A).  The operator commutes with permutations
%        of the Kronecker factors, so v{p} is symmetric as well;
%     4. solve the degree-d stationarity condition (linear in k{d}) using the
%        control Jacobian along k(x) (controlJacobianCoefficients) and the
%        degree-d coefficient of \ell_u(x,k(x))
%        (runningCostGradientCoefficients):  2*R2*k{d} = -(known terms).
%
%   The construction of the Kronecker system from Al'Brecht's expansion and
%   its solution using an N-Way version of the Bartels-Stewart algorithm is
%   found in
%
%     Borggaard and Zietsman, On Approximating Polynomial-Quadratic Regulator
%       Problems, IFAC-PapersOnLine, 54(9), 329-334.
%
%   Details about how to run this function, including necessary libraries
%   and example scripts, can be found at https://github.com/jborggaard/QQR
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  setKroneckerToolsPath

  if ( nargin<5 )
    error('pqrGeneralized: expects at least 5 inputs');
  end
  if ( nargin<6 ),  Nxx = [];  end
  if ( nargin<7 ),  Nxu = [];  end
  if ( nargin<8 ),  Nuu = [];  end
  if ( nargin<11 || isempty(verbose) )
    verbose = false;   % a flag for more detailed output
  end
  if ( nargin<12 || isempty(lqrMethod) )
    lqrMethod = 'default';   % lqr if available, otherwise the Schur solver
  end
  if ( nargin<13 )
    S = [];
  end

  % some input consistency checks: A nxn, B nxm, Q nxn SPSD, R mxm SPD
  n = size(A,1);
  m = size(B,2);

  % running cost as Kronecker coefficient rows, plus its quadratic part
  [Q,R,S,Q2,R2,N] = pqrNormalizeCost(Q,R,S,n,m);

  % validate the system.  E is kept: the nonlinear terms are never
  % multiplied by inv(E).  With f the right-hand side of E x' = f(x,u), the
  % HJB equation is v_x E^{-1} f + ell = 0, so the code below uses the
  % gradient coefficients E^{-T} G{j} (n-by-n^(j-1)) in place of G{j},
  % and the Kronecker sum (E\(A+B*k{1}))' = (A+B*k{1})'/E'.
  [A,B,Nxx,Nxu,Nuu,E] = pqrNormalizeSystem(E,A,B,Nxx,Nxu,Nuu,true);
  if ( isempty(E) )
    EtSolve = @(M) M;
  else
    [EtSolve,Esolve] = factorSolvers(E);
  end

  if ( nargin<9 || isempty(degree) )
    degNxu = 0;
    for a=1:size(Nxu,1)
      for b=1:size(Nxu,2)
        if ( ~isempty(Nxu{a,b}) ), degNxu = max(degNxu,a+b); end
      end
    end
    degree = max([2, lastNonempty(Nxx), degNxu, lastNonempty(Nuu)]);
  end
  if ( degree<1 )
    error('pqrGeneralized: degree must be at least 1');
  end

  % define the vec function for readability
  vec = @(X) X(:);

  if ( nargin<10 || isempty(solver) )
    solver = 'default';   % solveKroneckerSum picks a solver for each degree
  end

  k = cell(1,degree);
  v = cell(1,degree+1);
  G = cell(1,degree+1);    % G{j} is E^{-T} times the gradient of v{j}, [n,n^(j-1)]

  comp = zeros(1,degree);  % store computational times
  %=============================================================================
  %  Compute the degree=1 feedback solution
  %=============================================================================
  tic
  if ( isempty(E) )
  [KK,PP,lqrMethod] = solveLQR(A,B,Q2,R2,N,lqrMethod);
  else
    [KK,PP,lqrMethod] = solveLQR(Esolve(A),Esolve(B),Q2,R2,N,lqrMethod);
  end

  k{1} =-KK;
  v{2} = vec(PP).';
  G{2} = EtSolve(kronMonomialGradient(v{2},n,2));  % E^{-T}*2*PP, reused

  % the n-Way Lyapunov systems all use the transposed closed-loop matrix
  % (with E, the Kronecker sum is formed from ABKT/E')
  ABKT = full(A+B*k{1}).';
  Et   = E.';
  used = cell(1,degree);   % the solver used at each degree

  comp(1) = toc;

  %=============================================================================
  %  Compute the degree d=2,...,degree feedback solutions
  %=============================================================================
  for d=2:degree
    tic
    p = d+1;

    %  Closed-loop field and control Jacobian from the known coefficients.
    %  k{d} is not known yet, so its contributions are absent.
    F = closedLoopCoefficients(k,A,B,Nxx,Nxu,Nuu,d);
    U = controlJacobianCoefficients(k,Nxu,Nuu,n,m,d-1);

    %---------------------------------------------------------------------------
    %  Right-hand side of the degree p HJB equation.
    %  Terms in k{d} are omitted: they are (v_x f_u + ell_u) at degree 1
    %  times k{d}, which vanishes by the linear feedback solution.
    %---------------------------------------------------------------------------
    bb = zeros(n^p,1);
    L  = runningCostCoefficients(k,Q,R,S,n,p,true);
    if ( hasTerm(L,p) )
      bb = bb + L{p}.';
    end
    L = [];
    for j=2:d
      q = p-j+1;
      if ( hasTerm(F,q) )
        bb = bb + vec(G{j}.'*F{q});
      end
    end

    %  The p-way Lyapunov operator commutes with permutations of the
    %  Kronecker factors, so a symmetrized right-hand side gives a
    %  symmetrized v{p} (to rounding); v{p} is not symmetrized again.
    F  = [];                                   % no longer needed
    bb = kronMonomialSymmetrize(bb,n,p);
    bb = -bb;
    [v{p},used{d}] = KroneckerSumSolver(ABKT,bb,p,solver,Et);
    bb = [];
    v{p} = real(v{p}(:)).';
    G{p} = EtSolve(kronMonomialGradient(v{p},n,p));

    %---------------------------------------------------------------------------
    %  Degree d term from the Bellman equation (linear in k{d}):
    %     v_x(x) f_u(x,k(x)) + 2 k(x)' R = 0
    %---------------------------------------------------------------------------
    res = B.'*G{p};                            % size [m,n^d]
    for j=2:d
      q = d-j+1;                               % degree of the U term
      if ( hasTerm(U,q) )
        for l=1:m
          %  the coefficients of G{j}'*U{q}(:,l,:) are indexed (a,b) with
          %  b fastest in kron(x^(j-1),x^(q))
          Gu = G{j}.'*reshape(U{q}(:,l,:),n,n^q);
          res(l,:) = res(l,:) + reshape(Gu.',1,[]);
        end
      end
    end

    Lu = runningCostGradientCoefficients(k,R,S,n,m,d);
    if ( hasTerm(Lu,d) )
      res = res + Lu{d};
    end

    k{d} =-0.5*(R2\res);
    k{d} = kronMonomialSymmetrize(k{d},n,d);   % each row

    comp(d) = toc;
  end

  if ( verbose )
    for i=1:degree
      fprintf('pqrGeneralized: CPU time for degree %d controls: %g',i,comp(i));
      if ( i==1 ), fprintf(' (%s)',lqrMethod);      end
      if ( i>1  ), fprintf(' (%s solver)',used{i}); end
      fprintf('\n');
    end
  end

end % function pqrGeneralized


function [EtSolve,Esolve] = factorSolvers(E)
%factorSolvers  Function handles for E'\M and E\M from one LU factorization.
%  E is factored as a dense matrix even when it is sparse: n is modest in
%  PQR (the coefficients have n^d entries), and the right-hand sides
%  E^{-T}*G{p} have n^(p-1) columns, where dense triangular solves (BLAS-3)
%  are much faster than sparse ones.
  [L,U,P] = lu(full(E));                     % P*E = L*U
  Esolve  = @(M) U\(L\(P*M));
  EtSolve = @(M) P.'*(L.'\(U.'\M));
end % function factorSolvers


function [tf] = hasTerm(C,d)
  tf = length(C)>=d && ~isempty(C{d});
end % function hasTerm


function [d] = lastNonempty(C)
  d = 0;
  for i=1:length(C)
    if ( ~isempty(C{i}) ), d = i; end
  end
end % function lastNonempty
