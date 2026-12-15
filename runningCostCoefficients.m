function [L] = runningCostCoefficients(k,Q,R,S,n,maxDegree)
%runningCostCoefficients Kronecker coefficients of running cost along u = k(x).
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
%  Usage:  L = runningCostCoefficients(k,Q,R,S,n,maxDegree);
%
%  Inputs:
%     k          cell array of feedback coefficients, k{d} is m-by-n^d
%     Q,R,S      the cost terms as returned by pqrNormalizeCost
%     n          number of states
%     maxDegree  highest degree of L to compute
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  L = cell(1,maxDegree);

  for d=2:min(length(Q),maxDegree)
    if ( ~isempty(Q{d}) )
      L{d} = Q{d};
    end
  end

  for d=2:length(R)                       % R{d}*k(x)^(d)
    if ( isempty(R{d}) ), continue, end
    C = kronPolyPower(k,d,maxDegree);
    for j=1:length(C)
      if ( ~isempty(C{j}) )
        L{j} = addTerm(L{j},R{d}*C{j});
      end
    end
  end

  for a=1:size(S,1)                       % S{a,b}*kron(x^(a),k(x)^(b))
    for b=1:size(S,2)
      if ( isempty(S{a,b}) || maxDegree-a<1 ), continue, end
      C = kronPolyPower(k,b,maxDegree-a);
      for q=1:length(C)
        if ( ~isempty(C{q}) )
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
