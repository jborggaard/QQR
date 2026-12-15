function [ell,ellu] = runningCost(x,u,Q,R,S)
%runningCost Evaluates a polynomial running cost and its control gradient.
%
%  Evaluates
%
%     \ell(x,u) = sum_d Q{d}*x^(d) + sum_d R{d}*u^(d)
%               + sum_{a,b} S{a,b}*kron(x^(a),u^(b))
%
%  and its gradient with respect to u (a 1-by-m row) directly, without the
%  feedback-composed coefficients used by pqrGeneralized.  Q, R and S may be
%  in any form accepted by pqrNormalizeCost.
%
%  Usage:  [ell,ellu] = runningCost(x,u,Q,R,S);
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  if ( nargin<5 ), S = []; end
  x = x(:);  u = u(:);
  n = length(x);  m = length(u);
  [Q,R,S] = pqrNormalizeCost(Q,R,S,n,m);

  ell  = 0;
  ellu = zeros(1,m);

  for d=2:length(Q)
    if ( ~isempty(Q{d}) ), ell = ell + Q{d}*KroneckerPower(x,d); end
  end
  for b=2:length(R)
    if ( isempty(R{b}) ), continue, end
    ell  = ell  + R{b}*KroneckerPower(u,b);
    ellu = ellu + R{b}*powerJacobian(u,b);
  end
  for a=1:size(S,1)
    for b=1:size(S,2)
      if ( isempty(S{a,b}) ), continue, end
      xa   = KroneckerPower(x,a);
      ell  = ell  + S{a,b}*kron(xa,KroneckerPower(u,b));
      ellu = ellu + S{a,b}*kron(xa,powerJacobian(u,b));
    end
  end

end % function runningCost


function [J] = powerJacobian(u,k)
%powerJacobian  d(u^(k))/du, an m^k-by-m matrix (product rule).
  m = length(u);
  I = eye(m);
  J = zeros(m^k,m);
  for j=1:k
    J = J + kron(kron(KroneckerPowerOrOne(u,j-1),I),KroneckerPowerOrOne(u,k-j));
  end
end % function powerJacobian


function [y] = KroneckerPowerOrOne(u,k)
  if ( k==0 )
    y = 1;
  else
    y = KroneckerPower(u,k);
  end
end % function KroneckerPowerOrOne
