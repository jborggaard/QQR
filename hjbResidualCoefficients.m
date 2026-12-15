function [C] = hjbResidualCoefficients(k,v,E,A,B,Q,R,Nxx,Nxu,Nuu,S)
%hjbResidualCoefficients Kronecker coefficients of the HJB residual by degree.
%
%  Returns the coefficients of the polynomial
%
%     r(x) = v_x(x) f(x,k(x)) + \ell(x,k(x))
%          = C{2}*kron(x,x) + C{3}*kron(kron(x,x),x) + ...
%
%  where C{d} is a 1-by-n^d row (C{1} is empty).  The coefficients are
%  symmetrized (using kronMonomialSymmetrize), so C{d} = 0 implies the degree d
%  term in r(x) vanishes.  For [k,v] = pqrGeneralized(...,degree), every C{d}
%  with d = 2,...,degree+1 should be (to round-off) zero.  The first
%  nonzero higher degree term is the truncation error of the polynomial
%  approximation.
%
%  This function does not use the recursion within pqrGeneralized.  It rebuilds
%  the closed-loop RHS and the gradient of v from the returned coefficients
%  and the original problem data.
%
%  Usage:  C = hjbResidualCoefficients(k,v,E,A,B,Q,R,Nxx,Nxu,Nuu,S);
%
%  Inputs:  the outputs k,v and the inputs of pqrGeneralized
%
%  Output:  C, a cell array with C{d} of size [1,n^d]
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  if ( nargin<8 ),  Nxx = [];  end
  if ( nargin<9 ),  Nxu = [];  end
  if ( nargin<10 ), Nuu = [];  end
  if ( nargin<11 ), S   = [];  end

  [A,B,Nxx,Nxu,Nuu] = pqrNormalizeSystem(E,A,B,Nxx,Nxu,Nuu);
  n = size(A,1);
  m = size(B,2);
  [Q,R,S] = pqrNormalizeCost(Q,R,S,n,m);
  vec = @(X) X(:);

  degree = length(k);
  F = closedLoopCoefficients(k,A,B,Nxx,Nxu,Nuu,degree);

  C = {};
  for j=2:length(v)
    Gj = kronMonomialGradient(v{j},n,j);
    for q=1:length(F)
      C = addToCell(C,j-1+q,vec(Gj.'*F{q}).');
    end
  end
  L = runningCostCoefficients(k,Q,R,S,n,2*degree);
  for d=2:length(L)
    if ( ~isempty(L{d}) )
      C = addToCell(C,d,L{d});
    end
  end

  for d=1:length(C)
    if ( ~isempty(C{d}) )
      C{d} = kronMonomialSymmetrize(C{d},n,d);
    end
  end

end % function hjbResidualCoefficients


function [C] = addToCell(C,i,M) % a function that eliminates initializing a sum
  if ( length(C)<i || isempty(C{i}) )
    C{i} = M;
  else
    C{i} = C{i} + M;
  end
end % function addToCell
