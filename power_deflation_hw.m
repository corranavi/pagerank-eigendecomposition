function [lambda_2, v_2, iter] = power_deflation_hw(A, lambda_1, v_1, tol, max_iter, x0)

n=size(A,1);
if nargin==3
    x0=rand(n-1,1);
    max_iter=1000;
    tol=1e-09;
end

i=min(find(abs(v_1)==max(abs(v_1))));

if i~=1
    B(1:i-1, 1:i-1) = A(1:i-1, 1:i-1) - v_1(1:i-1)/v_1(i)*A(i,1:i-1);
    if(i~=n )
        B(i:n-1, 1:i-1) = A(i+1:n, 1:i-1) - v_1(i+1:n )/v_1(i)*A(i, 1:i-1);
        B(1:i-1, i:n-1) = A(1:i-1, i+1:n) - v_1(1:i-1)/v_1(i)*A(i, i+1:n);
    end
end

if i~=n
    B(i:n-1, i:n-1) = A(i+1:n, i+1:n ) - v_1(i+1:n)/v_1(i)*A(i, i+1:n );
end

[lambda_2, w_prime, iter]=power_method_hw(B, x0(1:n-1), max_iter, tol);

if i~=1
    w(1:i-1,1)=w_prime(1:i-1);
end

w(i)=0;
if i~=n 
    w(i+1:n,1)=w_prime(i:n-1);
end

v_2=(lambda_2-lambda_1)*w+(A(i,:)*w)+(v_1/v_1(i));

end

