function [res,scale] = controlResidual(x,k,v,E,A,B,R,Nxx,Nxu,Nuu,S)
%controlResidual Evaluates v_x f_u + ell_u at a state, and its magnitude.
%
%  Computes the 1-by-m residual and the variable scale
%
%     res   = v_x(x) f_u(x,k(x)) + \ell_u(x,k(x))
%     scale = |v_x f_u| + |\ell_u(x,k(x))|
%
%  so that res/scale is the relative violation of the stationarity condition
%  (Bellman equation).  Only the returned coefficients k,v and the original 
%  problem data are used.
%
%  Usage:  [res,scale] = controlResidual(x,k,v,E,A,B,R,Nxx,Nxu,Nuu,S);
%
%  Inputs:  a state x of size [n,1]
%           the inputs and outputs of pqrGeneralized
%             k,v 
%             E, A, B, R, Nxx, Nxu, Nuu, S    (Q isn't required)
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
  x = x(:);

  degree = length(k);
  U = controlJacobianCoefficients(k,Nxu,Nuu,n,m,max(degree-1,0));

  fu = B;                               % f_u along u = k(x), size [n,m]
  xq = 1;
  for q=1:length(U)
    xq = kron(xq,x);      % x^(q)
    if ( ~isempty(U{q}) )
      fu = fu + reshape(reshape(U{q},n*m,n^q)*xq,n,m);
    end
  end

  vx = zeros(n,1);
  xk = 1;
  for j=2:length(v)
    xk = kron(xk,x);      % x^(k)  (is there a win in combining this with above?)
    vx = vx + kronMonomialGradient(v{j},n,j)*xk;
  end

  u = kronPolyEval(k,x,degree);

  term1 = vx.'*fu;
  [~,term2] = runningCost(x,u,[],R,S);
  res   = term1 + term2;
  scale = abs(term1) + abs(term2);

end % function controlResidual
