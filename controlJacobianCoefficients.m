function [U] = controlJacobianCoefficients(k,Nxu,Nuu,n,m,maxDegree)
%controlJacobianCoefficients Kronecker coefficients of df/du along u = k(x).
%
%  For the explicit polynomial system
%
%     \dot{x} = f(x,u) = A*x + B*u + sum_d Nxx{d}*x^(d)
%                      + sum_{a,b} Nxu{a,b}*kron(x^(a),u^(b)) + sum_d Nuu{d}*u^(d),
%
%  the n-by-m Jacobian df/du evaluated along the feedback u = k(x) is
%
%     df/du(x,k(x)) = B + sum_d U{d} x^(d),
%
%  where x^(d) = kron(x,...,x) has d copies of x.  U{d} has size [n,m,n^d] and
%  U{d}(:,l,:) holds the n-by-n^d coefficients of the l-th column.  The
%  constant term B is not included in U.
%
%  Terms that depend on k (from Nuu{p} and Nxu{a,b}, b >= 2) are kept up to
%  degree maxDegree; the terms Nxu{a,1} are always included since they do
%  not depend on k.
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

  U = cell(1,max(maxDegree,size(Nxu,1)));

  for a=1:size(Nxu,1)
    if ( size(Nxu,2)<1 || isempty(Nxu{a,1}) ), continue, end
    %  columns of Nxu{a,1} are ordered (i_x,i_u) with i_u fastest, so a
    %  column-major reshape splits them correctly.
    U{a} = addTerm(U{a},reshape(Nxu{a,1},n,m,n^a));
  end

  %  Nxu{a,b}*kron(x^(a),d(u^(b))/du) along u = k(x), b >= 2
  for b=2:size(Nxu,2)
    rows = find(~cellfun(@isempty,Nxu(:,b))).';
    rows = rows(rows<maxDegree);
    if ( isempty(rows) ), continue, end
    J = kronPolyPowerJacobian(k,b,n,maxDegree-min(rows));
    for a=rows
      for q=1:min(length(J),maxDegree-a)
        if ( isempty(J{q}) ), continue, end
        term = zeros(n,m,n^(a+q));
        for l=1:m
          term(:,l,:) = reshape(kronIdentityRight(Nxu{a,b},n^a,...
                                reshape(J{q}(:,l,:),m^b,n^q)),n,1,n^(a+q));
        end
        U{a+q} = addTerm(U{a+q},term);
      end
    end
  end

  for p=2:length(Nuu)
    if ( isempty(Nuu{p}) ), continue, end
    J = kronPolyPowerJacobian(k,p,n,maxDegree);
    for q=1:length(J)
      if ( isempty(J{q}) ), continue, end
      term = zeros(n,m,n^q);
      for l=1:m
        term(:,l,:) = reshape(Nuu{p}*reshape(J{q}(:,l,:),m^p,n^q),n,1,n^q);
      end
      U{q} = addTerm(U{q},term);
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
