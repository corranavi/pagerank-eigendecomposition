function [lambda_mu, x, iter, A] = power_method_shift_sparse(alpha,G,d,z, x0, mu, max_iter, tol)

%check 
[m,n]=size(G);
if m~=n
    error('The matrix is not squared.')
end
if nargin == 4
    %alternative initialization
    x0=ones(m,1);
    max_iter=100;
    tol=1e-09;
    mu=0;
end

D=diag(d);
e=ones(m,1);
A=alpha*G*D+e*z'; 

[L,U]=lu(A-mu*eye(m));
x0=x0/norm(x0);
%new------------------------------------
z0=L\x0;
provv=U\z0;
%---------------------------------------
lambda=x0'*provv;
iter=0;
err=tol*abs(lambda)+1;



while (err>tol*abs(lambda)) && (iter<=max_iter)
    x=provv;
    x=x/norm(x);
    %new-------
    z=L\x;
    provv=U\z;
    %------------
    lambda_new=x'*provv;
    err=abs(lambda_new-lambda);
    lambda=lambda_new;
    iter=iter+1;
end

lambda_mu=1/lambda + mu;
iter=iter-1;

end


