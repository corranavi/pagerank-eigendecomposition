
%y=normalization of the partial solution
%x new is A*y (i.e. previous solution normalized)
%the new lambda is y'Ay

function [lambda, x, iter, A] = power_method_sparse(alpha,G,d,z, x0, max_iter, tol)

%check preventivi
[m,n]=size(G);
if m~=n
    error('Matrix not squared.')
end
if nargin == 4
    %devo inizializzare x0 e max_iter
    x0=ones(m,1);
    max_iter=100;
    tol=1e-09;
end

x0=x0/norm(x0);

D=diag(d);
e=ones(m,1);
A=alpha*G*D+e*z'; 

provv=A*x0;
lambda=x0'*provv;
iter=0;
err=tol*abs(lambda)+1;

while (err>tol*abs(lambda)) && (iter<=max_iter)
    x=provv;
    x=x/norm(x);
    provv=A*x;
    lambda_new=x'*provv;
    err=abs(lambda_new-lambda);
    lambda=lambda_new;
    iter=iter+1;
end

iter=iter-1;

end

