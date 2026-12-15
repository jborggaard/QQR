function [Lu] = runningCostGradientCoefficients(k,R,S,n,m,maxDegree)
%runningCostGradientCoefficients Coefficients of d(ell)/du along u = k(x).
%
%  For the polynomial running cost (see pqrNormalizeCost), returns the
%  coefficients of the column vector
%
%     \ell_u(x,k(x)).' = Lu{1}*x + Lu{2}*x^(2)+...+Lu{maxDegree}*x^(maxDegree),
%
%  with Lu{q} of size [m,n^q].  Q does not depend on u, so it is not needed.
%  There is no constant term since every cost term has degree >= 2.
%  Entries of k may be empty (absent terms).  For the quadratic term,
%  Lu{q} = 2*R2*k{q}.
%
%  Usage:  Lu = runningCostGradientCoefficients(k,R,S,n,m,maxDegree);
%
%  Inputs:
%     k          cell array of feedback coefficients, k{d} is m-by-n^d
%     R,S        the cost terms as returned by pqrNormalizeCost
%     n,m        number of states and controls
%     maxDegree  highest degree of Lu to compute
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  Lu = cell(1,maxDegree);

  for b=2:length(R)                       % R{b}*d(u^(b))/du
    if ( isempty(R{b}) ), continue, end
    J = kronPolyPowerJacobian(k,b,n,maxDegree);
    for q=1:length(J)
      if ( isempty(J{q}) ), continue, end
      tmp = zeros(m,n^q);
      for l=1:m
        tmp(l,:) = R{b}*reshape(J{q}(:,l,:),m^b,n^q);
      end
      Lu{q} = addTerm(Lu{q},tmp);
    end
  end

  for a=1:size(S,1)                       % S{a,b}*kron(x^(a),d(u^(b))/du)
    for b=1:size(S,2)
      if ( isempty(S{a,b}) || a>maxDegree ), continue, end
      if ( b==1 )
        % columns of S{a,1} are ordered (i_x,i_u) with i_u fastest
        Lu{a} = addTerm(Lu{a},reshape(S{a,1},m,n^a));
      elseif ( maxDegree-a>=1 )
        J = kronPolyPowerJacobian(k,b,n,maxDegree-a);
        for q=1:length(J)
          if ( isempty(J{q}) ), continue, end
          tmp = zeros(m,n^(a+q));
          for l=1:m
            tmp(l,:) = kronIdentityRight(S{a,b},n^a,reshape(J{q}(:,l,:),m^b,n^q));
          end
          Lu{a+q} = addTerm(Lu{a+q},tmp);
        end
      end
    end
  end

end % function runningCostGradientCoefficients


function [C] = addTerm(C,D)
  if ( isempty(C) )
    C = D;
  else
    C = C + D;
  end
end % function addTerm
