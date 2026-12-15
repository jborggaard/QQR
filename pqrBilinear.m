function [k,v] = pqrBilinear(A,B,Q,R,Nxx,Nxu,Nuu,degree,solver,verbose)
%pqrBilinear Approximation to the polynomial-quadratic-regulator (PQR) problem.
%   A polynomial-bilinear system is provided in Kronecker product form
%
%     \dot{x} = A*x + B*u + Nxx{2}*kron(x,x) + Nxx{3}*kron(kron(x,x),x) + ...
%                         + Nxu{1}*kron(x,u) + Nxu{2}*kron(kron(x,x),u) + ...
%                         + Nuu*kron(u,u)
%
%   with the quadratic running cost term
%
%     \ell(x,u) = x'*Q*x + u'*R*u
%
%   It keeps the interface of the original pqrBilinear, but the computation
%   is done by pqrGeneralized, so any degree is allowed and Nxu may have any
%   number of terms.  (pqrGeneralized also accepts higher-degree Nuu terms,
%   a mass matrix E and polynomial costs; call it directly for those.)
%
%   The output is a polynomial approximation to the value function v
%   and the feedback control k, as in pqr:
%    v{2} = v2, v{3} = v3, etc.   and   k{1} = k1, k{2} = k2, etc.
%
%   Usage:  [k,v] = pqrBilinear(A,B,Q,R,Nxx,Nxu,Nuu,degree,solver,verbose);
%
%   Inputs:
%     A,B,Q,R  as in lqr, sizes [n,n], [n,m], [n,n], and [m,m]
%     Nxx      cell array, Nxx{p} is [n,n^p] (Nxx{1} unused), or a single
%              [n,n^2] matrix
%     Nxu      cell array, Nxu{p} is [n,n^p*m], or a single [n,n*m] matrix
%     Nuu      the quadratic control term, size [n,m^2] (or [] if absent)
%     degree   (optional) degree of the feedback law (default 2)
%     solver   (optional) the Kronecker sum solver, passed to
%              KroneckerSumSolver (default 'default': spectral with a
%              Bartels-Stewart fallback)
%     verbose  (optional) print CPU times for each degree (default 'false')
%
%   Outputs:  for each 1<=l<=degree, v{l+1} is (1 \times n^(l+1)) and k{l}
%             is (m \times n^l).  Unlike the original pqrBilinear, k{l} is
%             symmetrized; it defines the same feedback polynomial.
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

  if ( nargin<7 )
    error('pqrBilinear: expects at least 7 inputs');
  end
  if ( nargin<8  || isempty(degree) ),   degree  = 2;         end
  if ( nargin<9  || isempty(solver) ),   solver  = 'default'; end
  if ( nargin<10 || isempty(verbose) ), verbose = false;      end

  [k,v] = pqrGeneralized([],A,B,Q,R,Nxx,Nxu,Nuu,degree,solver,verbose);

end % function pqrBilinear
