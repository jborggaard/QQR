function [U] = controlJacobianCoefficients(k,Nxu,Nuu,n,m,maxDegree)
%controlJacobianCoefficients Kronecker coefficients of df/du along u = k(x).
%
%  For the explicit polynomial system
%
%     \dot{x} = f(x,u) = A*x + B*u + sum_d Nxx{d}*x^(d)
%                      + sum_d Nxu{d}*kron(x^(d),u) + sum_d Nuu{d}*u^(d),
%
%  the n-by-m Jacobian df/du evaluated along the feedback u = k(x) is
%
%     df/du(x,k(x)) = B + sum_d U{d} x^(d),
%
%  where x^(d) = kron(x,...,x) has d copies of x.  U{d} has size [n,m,n^d] and
%  U{d}(:,l,:) holds the n-by-n^d coefficients of the l-th column.  The
%  constant term B is not included in U.
%
%  Terms from Nuu are kept up to degree maxDegree; terms from Nxu are always
%  included since they do not depend on k.
%
%  Usage:  U = controlJacobianCoefficients(k,Nxu,Nuu,n,m,maxDegree);
%
%  Inputs:
%     k          cell array of feedback coefficients, k{d} is m-by-n^d
%     Nxu,Nuu    cell arrays of nonlinear terms (see pqrNormalizeSystem)
%     n,m        number of states and controls
%     maxDegree  highest degree retained from the Nuu terms
%
%  Output:
%     U          cell array, U{d} has size [n,m,n^d]
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  U = cell(1,max(maxDegree,length(Nxu)));

  for a=1:length(Nxu)
    if ( isempty(Nxu{a}) ), continue, end
    %  columns of Nxu{a} are ordered (i_x,i_u) with i_u fastest, so a
    %  column-major reshape splits them correctly.
    U{a} = addTerm(U{a},reshape(Nxu{a},n,m,n^a));
  end

  for p=2:length(Nuu)
    if ( isempty(Nuu{p}) ), continue, end
    J = kronPolyPowerJacobian(k,p,n,maxDegree);
    for d=1:length(J)
      if ( isempty(J{d}) ), continue, end
      term = zeros(n,m,n^d);
      for l=1:m
        term(:,l,:) = reshape(Nuu{p}*reshape(J{d}(:,l,:),m^p,n^d),n,1,n^d);
      end
      U{d} = addTerm(U{d},term);
    end
  end

end % function controlJacobianCoefficients


function [C] = addTerm(C,D)  % shortcut so we don't need to initialize a sum
  if ( isempty(C) )
    C = D;
  else
    C = C + D;
  end
end % function addTerm
