function [F] = closedLoopCoefficients(k,A,B,Nxx,Nxu,Nuu,maxDegree)
%closedLoopCoefficients Kronecker coefficients of the closed-loop vector field.
%
%  Given a polynomial system
%
%     \dot{x} = A*x + B*u + sum_d Nxx{d}*x^(d)
%                         + sum_{a,b} Nxu{a,b}*kron(x^(a),u^(b))
%                         + sum_d Nuu{d}*u^(d)
%
%  with the polynomial feedback  u = k{1}*x + k{2}*x^(2) + ...,  
%  this function returns the coefficients of the closed-loop system
%
%     \dot{x} = f(x,u(x)), where
%
%     f(x,u(x)) = F{1}*x + F{2}*x^(2) + ... + F{maxDegree}*x^(maxDegree),
%
%  and x^(d) = kron(x,kron(x,...,x)) has d copies of x and F{d} is n-by-n^d.
%
%  This is useful for simplifying closed-loop simulations.  It is also used
%  within pqrGeneralized where the unknown entries of k can be empty.
%  Note that the term B*k{d} is not required to compute v{d+1} 
%  (it cancels using the feedback identity involving k{1} in the term for v{d+1}).
%
%  Usage:  F = closedLoopCoefficients(k,A,B,Nxx,Nxu,Nuu,maxDegree);
%
%  Inputs:
%     k            cell array of feedback coefficients, k{d} is m-by-n^d
%     A,B          linear terms of the explicit system
%     Nxx,Nxu,Nuu  cell arrays of the nonlinear terms (see pqrNormalizeSystem)
%     maxDegree    highest degree of F to compute (>= 1)
%
%  Output:
%     F            cell array, F{d} is n-by-n^d, d = 1,...,maxDegree
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  n = size(A,1);

  F = cell(1,maxDegree);
  F{1} = A + B*k{1};       % the closed-loop of the linearized system

  %  Kronecker powers of u(x), k(x)^(p), for every power p >= 2 that occurs
  %  in Nuu{p} or Nxu{a,p}, computed once
  pMax = max([length(Nuu), size(Nxu,2)]);
  kPower = cell(1,pMax);
  for p=2:pMax
    used = ( p<=length(Nuu) && ~isempty(Nuu{p}) ) || ...
           ( p<=size(Nxu,2) && any(~cellfun(@isempty,Nxu(:,p))) );
    if ( used )
      kPower{p} = kronPolyPower(k,p,maxDegree);
    end
  end

  for d=2:maxDegree        % collect all coefficients of x^(d) in F{d}=Fd
    Fd = zeros(n,n^d);

    if ( hasTerm(k,d) )
      Fd = Fd + B*k{d};
    end

    if ( hasTerm(Nxx,d) )
      Fd = Fd + Nxx{d};
    end

    for a=1:min(size(Nxu,1),d-1)    % Nxu{a,b}*kron(x^(a),k(x)^(b))
      r = d-a;                      % degree contributed by k(x)^(b)
      if ( size(Nxu,2)>=1 && ~isempty(Nxu{a,1}) && hasTerm(k,r) )
        Fd = Fd + kronIdentityRight(Nxu{a,1},n^a,k{r});
      end
      for b=2:size(Nxu,2)
        if ( ~isempty(Nxu{a,b}) && hasTerm(kPower{b},r) )
          Fd = Fd + kronIdentityRight(Nxu{a,b},n^a,kPower{b}{r});
        end
      end
    end

    for p=2:length(Nuu)             % Nuu{p}*u(x)^(p)
      if ( ~isempty(Nuu{p}) && hasTerm(kPower{p},d) )
        Fd = Fd + Nuu{p}*kPower{p}{d};
      end
    end

    F{d} = Fd;
  end

end % function closedLoopCoefficients


function [C] = addTerm(C,D)
  if ( isempty(C) )
    C = D;
  else
    C = C + D;
  end
end % function addTerm


function [tf] = hasTerm(C,d)
  tf = length(C)>=d && ~isempty(C{d});
end % function hasTerm
