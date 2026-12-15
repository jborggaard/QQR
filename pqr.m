function [k,v] = pqr(A,B,Q,R,N,degree,solver,verbose)
%PQR Albrecht's approximation to the polynomial-quadratic-regulator problem
%   A polynomial system is provided in Kronecker product form
%     \dot{x} = A*x + B*u + N{2}*kron(x,x) + N{3}*kron(kron(x,x),x) + ...,
%   with running cost
%     \ell(x,u) = x'*Q*x + u'*R*u
%
%     note:  Terms in the cell array, N, are polynomial nonlinear terms and
%            *NOT* the bilinear term found in lqr!
%
%   This function returns an approximation to the HJB equations for computing
%   the optimal feedback control up to "degree".  It keeps the interface of
%   the original pqr, but the computation is done by pqrGeneralized.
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
%   Usage:  [k,v] = pqr(A,B,Q,R,N,degree,solver,verbose);
%
%   Inputs:
%     A,B,Q,R  as in lqr, sizes [n,n], [n,m], [n,n] and [m,m]
%     N        a cell array of polynomial terms, N{1} is unused and N{p} is
%              of size [n,n^p]
%     degree   (optional) degree of the feedback law (default 2)
%     solver   (optional) the Kronecker sum solver, passed to
%              KroneckerSumSolver: 'default' (spectral with a Bartels-Stewart
%              fallback option), 'BartelsStewart', 'LyapunovRecursive',
%              'LaplaceRecursive', 'dense', ...  
%
%              The default is now 'default', not 'BartelsStewart'.
%
%     verbose  (optional) print CPU times for each degree (default true, as
%              in the original pqr)
%
%   Outputs:
%     k  a cell array of the polynomial feedback terms, k{l} is [m,n^l]
%     v  a cell array of the value function terms, v{l+1} is [1,n^(l+1)]
%        (both symmetrized)
%
%   References:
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

  if ( nargin<5 )
    error('pqr: expects at least 5 inputs');
  end
  if ( nargin<6 || isempty(degree) ),   degree  = 2;         end
  if ( nargin<7 || isempty(solver) ),   solver  = 'default'; end
  if ( nargin<8 || isempty(verbose) ),  verbose = false;     end

  if ( ~iscell(N) || length(N)<2 )
    error('pqr: N must be a cell array with at least the quadratic term N{2}')
  end

  [k,v] = pqrGeneralized([],A,B,Q,R,N,[],[],degree,solver,verbose);

end % function pqr
