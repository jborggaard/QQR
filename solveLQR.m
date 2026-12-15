function [K,P,method] = solveLQR(A,B,Q,R,N,method)
%solveLQR Solves the linear-quadratic regulator problem (the degree 1 PQR term).
%
%  Computes the stabilizing solution P of the algebraic Riccati equation
%
%     A'*P + P*A - (P*B+N)*inv(R)*(B'*P+N') + Q = 0
%
%  and the gain K = inv(R)*(B'*P+N'), so that u = -K*x, for the cost
%  x'*Q*x + u'*R*u + 2*x'*N*u, exactly as returned by [K,P] = lqr(A,B,Q,R,N).
%
%  Usage:  [K,P] = solveLQR(A,B,Q,R);
%          [K,P,method] = solveLQR(A,B,Q,R,N,method);
%
%  Inputs:
%     A,B,Q,R  as in lqr: sizes [n,n], [n,m], [n,n] and [m,m]
%     N        (optional) cross term of size [n,m], or [] for zero
%     method   (optional) one of
%        'default'  'lqr' if it is available, otherwise 'schur'
%        'lqr'      Matlab's lqr (Control System Toolbox, or Octave's
%                   control package)
%        'care'     Matlab's care (Control System Toolbox)
%        'schur'    the ordered real Schur form of the Hamiltonian matrix,
%                   with an eigenvector fallback.  Doesn't require the toolbox.
%
%  Outputs:
%     K,P      the gain and Riccati solution
%     method   returns the method that was used, esp. when 'default' is called.
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Part of the QQR library.
%%

  if ( nargin<5 || isempty(N) )
    N = zeros(size(B));
  end
  if ( nargin<6 || isempty(method) )
    method = 'default';
  end
  method = lower(method);

  if ( strcmp(method,'default') )
    if ( exist('lqr')>=2 )            % a file or built-in function
      method = 'lqr';
    else
      method = 'schur';
    end
  end

  switch method
    case 'lqr'
      [K,P] = lqr(A,B,Q,R,N);

    case 'care'
      P = care(A,B,Q,R,N);
      K = R\(B.'*P+N.');

    case 'schur'
      %  remove the cross term:  A - B*inv(R)*N',  Q - N*inv(R)*N'
      P = careSchur(A-B*(R\N.'),B,Q-N*(R\N.'),R);
      K = R\(B.'*P+N.');

    otherwise
      error('solveLQR: unknown method ''%s''',method)
  end

end % function solveLQR


function [P] = careSchur(A,B,Q,R)
%careSchur  Stabilizing Riccati solution from the Hamiltonian matrix.
%
%  Uses the stable invariant subspace of H = [A, -G; -Q, -A'], G = B*inv(R)*B',
%  from the ordered real Schur form, falling back to eigenvectors if that
%  fails.  The result is checked against the Riccati equation.

  n = size(A,1);
  G = B*(R\B.');
  H = [A, -G; -Q, -A.'];

  P = [];
  try
    [U,T] = schur(H,'real');
    select = real(ordeig(T))<0;
    if ( sum(select)==n )
      [U,~] = ordschur(U,T,select);
      P = U(n+1:2*n,1:n)/U(1:n,1:n);
    end
  catch
    P = [];
  end

  if ( isempty(P) || any(~isfinite(P(:))) || riccatiResidual(A,G,Q,P)>1e-8 )
    [Z,D] = eig(H);
    stable = find(real(diag(D))<0);
    if ( length(stable)~=n )
      error('solveLQR: the Hamiltonian does not have %d stable eigenvalues',n)
    end
    U1 = Z(1:n,stable);
    U2 = Z(n+1:2*n,stable);
    if ( cond(U1)>1e10 )
      error(['solveLQR: the stable subspace is not full rank; the ',...
             'problem may not be stabilizable'])
    end
    P = U2/U1;
  end

  P = real(P+P.')/2;
  if ( riccatiResidual(A,G,Q,P)>1e-6 )
    error('solveLQR: the computed P does not solve the Riccati equation')
  end

end % function careSchur


function [r] = riccatiResidual(A,G,Q,P)
  res = A.'*P + P*A - P*G*P + Q;
  r = norm(res,1)/max(1,norm(Q,1));
end % function riccatiResidual
