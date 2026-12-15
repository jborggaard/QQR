function [res,scale] = hjbResidual(x,k,v,E,A,B,Q,R,Nxx,Nxu,Nuu,S)
%hjbResidual Evaluates the HJB residual at a state, and an estimate of its norm.
%
%  Computes
%
%     res   = v_x(x) f(x,k(x)) + \ell(x,k(x))
%     scale = |v_x f| + |\ell(x,k(x))|
%
%  so that res/scale is a meaningful relative error.  Only the returned
%  coefficients k,v and the original problem data are used.
%
%  Usage:  [res,scale] = hjbResidual(x,k,v,E,A,B,Q,R,Nxx,Nxu,Nuu,S);
%
%  Inputs:  
%       x                       - a state vector of size [n,1] 
%       k,v                     - the outputs from pqrGeneralized
%       E,A,B,Q,R,Nxx,Nxu,Nuu,S - the inputs to pqrGeneralized
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  if ( nargin<9 ),  Nxx = [];  end
  if ( nargin<10 ), Nxu = [];  end
  if ( nargin<11 ), Nuu = [];  end
  if ( nargin<12 ), S   = [];  end

  [A,B,Nxx,Nxu,Nuu] = pqrNormalizeSystem(E,A,B,Nxx,Nxu,Nuu);
  n = size(A,1);
  x = x(:);

  degree = length(k);
  F = closedLoopCoefficients(k,A,B,Nxx,Nxu,Nuu,degree);
  f = kronPolyEval(F,x,degree);

  vx = valueFunctionGradient(v,x,n);
  u  = kronPolyEval(k,x,degree);

  term1 = vx.'*f;
  term2 = runningCost(x,u,Q,R,S);
  res   = term1 + term2;
  scale = abs(term1) + abs(term2);

end % function hjbResidual


function [vx] = valueFunctionGradient(v,x,n)
%valueFunctionGradient  Evaluates the gradient (as a column) of v at x.
  vx = zeros(n,1);
  xk = 1;
  for j=2:length(v)
    xk = kron(xk,x);                    % xk = x^(j-1)
    vx = vx + kronMonomialGradient(v{j},n,j)*xk;
  end
end % function valueFunctionGradient
