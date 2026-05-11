function [lambda, x, iter] = power_method_hw(A, x0, max_iter, tol)

%check 
[m,n]=size(A);
if m~=n
    warning('Matrice non quadrata')
end
if nargin == 1
    %alternative initialization
    x0=ones(m,1);
    max_iter=100;
    tol=1e-09;
end

x0=x0/norm(x0);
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

