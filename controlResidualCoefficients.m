function [C] = controlResidualCoefficients(k,v,E,A,B,R,Nxx,Nxu,Nuu,S)
%controlResidualCoefficients Coefficients of v_x f_u + ell_u by degree.
%
%  Returns the coefficients of the (row vector) polynomial
%
%     s(x) = v_x(x) f_u(x,k(x)) + \ell_u(x,k(x))
%          = (C{1}*x + C{2}*kron(x,x) + ...).'
%
%  where C{d} is an m-by-n^d matrix whose rows are symmetrized
%  (kronMonomialSymmetrize), so C{d} = 0 means that the degree d part of s(x)
%  vanishes.  For [k,v] = pqrGeneralized(...,degree), every C{d} with
%  d = 1,...,degree should be zero to rounding error.  The Bellman equation
%  will then be satisfied up to and including degree=degree
%
%  Usage:  C = controlResidualCoefficients(k,v,E,A,B,R,Nxx,Nxu,Nuu,S);
%
%  (Q is not needed since it does not depend on u.)
%
%  Inputs:  the outputs k,v and the inputs of pqrGeneralized
%  Output:  C, a cell array with C{d} of size [m,n^d]
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  if ( nargin<7 ), Nxx = [];  end
  if ( nargin<8 ), Nxu = [];  end
  if ( nargin<9 ), Nuu = [];  end
  if ( nargin<10 ), S  = [];  end

  [A,B,Nxx,Nxu,Nuu] = pqrNormalizeSystem(E,A,B,Nxx,Nxu,Nuu);
  n = size(A,1);
  m = size(B,2);
  [~,R,S] = pqrNormalizeCost([],R,S,n,m);

  degree = length(k);
  U = controlJacobianCoefficients(k,Nxu,Nuu,n,m,max(degree-1,0));

  C = {};
  for j=2:length(v)
    Gj = kronMonomialGradient(v{j},n,j);
    C = addToCell(C,j-1,B.'*Gj);             % the constant term of f_u
    for q=1:length(U)
      if ( isempty(U{q}) ), continue, end
      blk = zeros(m,n^(j-1+q));
      for l=1:m
        Gu = Gj.'*reshape(U{q}(:,l,:),n,n^q);
        blk(l,:) = reshape(Gu.',1,[]);
      end
      C = addToCell(C,j-1+q,blk);
    end
  end
  Lu = runningCostGradientCoefficients(k,R,S,n,m,degree);
  for q=1:length(Lu)
    if ( ~isempty(Lu{q}) )
      C = addToCell(C,q,Lu{q});
    end
  end

  for d=1:length(C)
    if ( ~isempty(C{d}) )
      for l=1:m
        C{d}(l,:) = kronMonomialSymmetrize(C{d}(l,:),n,d);
      end
    end
  end

end % function controlResidualCoefficients


function [C] = addToCell(C,i,M)
  if ( length(C)<i || isempty(C{i}) )
    C{i} = M;
  else
    C{i} = C{i} + M;
  end
end % function addToCell
