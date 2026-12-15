function [k,v] = qqr(A,B,Q,R,N,degree,verbose,solver)
%QQR Albrecht's approximation to the quadratic-quadratic-regulator problem
%   A quadratic system is provided in Kronecker product form
%     \dot{x} = A*x + B*u + N*kron(x,x),  \ell(x,u) = x'*Q*x + u'*R*u
%
%     note:  the N term here is the quadratic nonlinearity, NOT the bilinear
%            term found in lqr!
%
%   This function returns an approximation to the HJB equations for computing
%   the optimal feedback control up to "degree".  It keeps the interface of
%   the original qqr, but the computation is now done by pqrGeneralized.
%
%   The output is a polynomial approximation to the value function v
%   and the feedback control k.  Generally,
%
%    v(x) = v2*kron(x,x) + v3*kron(kron(x,x),x) + ...
%    k(x) = k1*x + k2*kron(x,x) + k3*kron(kron(x,x),x) + ...
%
%   The elements of v and k are returned in a cell array:
%    v{2} = v2, v{3} = v3, etc.   and   k{1} = k1, k{2} = k2, etc.
%
%   Usage:  [k,v] = qqr(A,B,Q,R,N,degree,verbose,solver);
%
%   Inputs:
%     A,B,Q,R  as in lqr, sizes [n,n], [n,m], [n,n] and [m,m]
%     N        the quadratic term, size [n,n^2]
%     degree   (optional) degree of the feedback law (default 2)
%     verbose  (optional) print CPU times for each degree (default false)
%     solver   (optional) the Kronecker sum solver, passed to
%              KroneckerSumSolver: 'default' (spectral with a Bartels-Stewart
%              fallback), 'BartelsStewart', 'LyapunovRecursive',
%              'LaplaceRecursive', 'dense', ...  The default is now
%              'default', not 'BartelsStewart'.
%
%   Outputs:  if A is (n \times n) and B is (n \times m), then for each
%             1<=l<=degree, v{l+1} is (1 \times n^(l+1)) and k{l} is
%             (m \times n^l).  The coefficients are symmetrized
%             (kronMonomialSymmetrize).
%
%   References:
%     Borggaard and Zietsman, The Quadratic-Quadratic Regulator:
%       Proc. American Control Conference, Denver, CO, 2020.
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

  if ( nargin<5 )
    error('qqr: expects at least 5 inputs');
  end
  if ( nargin<6 || isempty(degree) ),   degree  = 2;         end
  if ( nargin<7 || isempty(verbose) ),  verbose = false;     end
  if ( nargin<8 || isempty(solver) ),   solver  = 'default'; end

  n = size(A,1);
  validateattributes(N,{'numeric'},{'size',[n,n^2]});

  [k,v] = pqrGeneralized([],A,B,Q,R,{[],N},[],[],degree,solver,verbose);

end % function qqr
