function [L] = runningCostCoefficients(k,Q,R,S,n,maxDegree,topOnly)
%runningCostCoefficients Kronecker coefficients of the running cost along u = k(x).
%
%  For the polynomial running cost (see pqrNormalizeCost)
%
%     \ell(x,u) = sum_d Q{d}*x^(d) + sum_d R{d}*u^(d)
%               + sum_{a,b} S{a,b}*kron(x^(a),u^(b))
%
%  and the feedback  u = k{1}*x + k{2}*x^(2) + ...,  returns the coefficients
%
%     \ell(x,k(x)) = L{2}*x^(2) + ... + L{maxDegree}*x^(maxDegree),
%
%  with L{d} of size [1,n^d] (L{1} is empty).  Entries of k may be empty:
%  an unknown feedback term is simply absent.
%
%  The quadratic control cost R{2}*kron(k(x),k(x)) is formed degree by
%  degree as k{j}'*reshape(R{2},m,m)*k{i}, which needs no m^2-by-n^d
%  coefficient arrays.  With topOnly = true only L{maxDegree} is computed
%  (pqrGeneralized needs just that one at each degree).
%
%  Usage:  L = runningCostCoefficients(k,Q,R,S,n,maxDegree);
%          L = runningCostCoefficients(k,Q,R,S,n,maxDegree,topOnly);
%
%  Inputs:
%     k          cell array of feedback coefficients, k{d} is m-by-n^d
%     Q,R,S      the cost terms as returned by pqrNormalizeCost
%     n          number of states
%     maxDegree  highest degree of L to compute
%     topOnly    (optional) only compute L{maxDegree} (default false)
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  if ( nargin<7 || isempty(topOnly) ), topOnly = false; end
  L = cell(1,maxDegree);
  if ( topOnly ), dMin = maxDegree; else, dMin = 2; end
  wanted = @(q) q>=dMin && q<=maxDegree;

  for d=dMin:min(length(Q),maxDegree)
    if ( ~isempty(Q{d}) )
      L{d} = Q{d};
    end
  end

  if ( length(R)>=2 && ~isempty(R{2}) )   % R{2}*kron(k(x),k(x)), degree by degree
    m  = sqrt(numel(R{2}));
    Rm = reshape(R{2},m,m);
    for q=dMin:maxDegree
      for i=1:q-1
        j = q-i;
        if ( i>length(k) || j>length(k) || isempty(k{i}) || isempty(k{j}) ), continue, end
        %  R{2}*kron(k{i},k{j}) as a row: kron(a,b) = vec(b*a.') for rows a,b
        L{q} = addTerm(L{q},reshape(k{j}.'*(Rm*k{i}),1,[]));
      end
    end
  end

  for b=3:length(R)                       % R{b}*k(x)^(b), b >= 3
    if ( isempty(R{b}) ), continue, end
    C = kronPolyPower(k,b,maxDegree);
    for q=1:length(C)
      if ( wanted(q) && ~isempty(C{q}) )
        L{q} = addTerm(L{q},R{b}*C{q});
      end
    end
  end

  for a=1:size(S,1)                       % S{a,b}*kron(x^(a),k(x)^(b))
    for b=1:size(S,2)
      if ( isempty(S{a,b}) || maxDegree-a<1 ), continue, end
      C = kronPolyPower(k,b,maxDegree-a);
      for q=1:length(C)
        if ( wanted(a+q) && ~isempty(C{q}) )
          L{a+q} = addTerm(L{a+q},kronIdentityRight(S{a,b},n^a,C{q}));
        end
      end
    end
  end

end % function runningCostCoefficients


function [C] = addTerm(C,D)
  if ( isempty(C) )
    C = D;
  else
    C = C + D;
  end
end % function addTerm
