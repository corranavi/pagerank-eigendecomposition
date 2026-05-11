close all
clear all
clc

%read txt file
filename='edges_file_matlab.txt';
try
    edgesfilematlab = readtable(filename);
    disp('File loaded into a table successfully.');
catch
    disp('Error loading the file into a table.');
end

%Construct G matrix
landing_i = table2array(edgesfilematlab(:,1));
starting_j = table2array(edgesfilematlab(:,2));

display('CONSTRUCTION OF G MATRIX')
G = sparse(landing_i,starting_j,1);
[m,n] = size(G);

%Check to add missing rows/columns. If any is missing, then it would
%be the 'tail' rows/columns (since otherwise a in-between row/column would
%be filled with a all-zeros vector)

if m > n
    warning('Adjacency matrix G not squared: |rows|>|columns|.')
    missing_columns = m-n;
    for (i=1:missing_columns)
        G(:,n+i)=zeros(m,1);
    end
    warning('Missing column(s) added.')
elseif m<n
    warning('Adjacency matrix G not squared: |columns|>|rows|.')
    missing_rows = n-m;
    for (i=1:missing_rows)
        G(m+i,:)=zeros(n,1)';
    end
    warning('Missing row(s) added.')
end

[m,n]=size(G);
if m==n
    display('The adjacency matrix G is squared.')
end 
 
%1. visualize sparsity pattern
display(' ');
figure(1)
spy(G)
title('Sparsity schema of G')
display(['Density of G: ', num2str(nnz(G)/(m*n))])
display(['Sum of the columns of M: ', num2str(sum(sum(G,1)))])

%Question 3:
% In-degree & Out-degree
for i=1:size(G,1)
    in_degree(i)=sum(G(i,:)); %summing along the row - the numner of edges arriving to page i
    out_degree(i)=sum(G(:,i)); %summing along the column - the number of edges starting from page i to all the rows
end
r=in_degree(:);
c=out_degree(:);
c=reshape(c, 1, 2500);

c_not_null=logical(c); % to keep trace of the not null columns


%5 
% Normalize columns
display(' ');
display('CONSTRUCTION OF M MATRIX.')
M=G;
M(:, c_not_null)=(G(:,c_not_null)./c(c_not_null));
display(['Density of M: ', num2str(nnz(M)/(m*n))]);
display(['Sum of the columns of M: ', num2str(sum(sum(M,1)))])
%to show that it is not a stochastic matrix yet
figure(2)
spy(M)
title('Sparsity schema of M')

% 7
display(' ');
display('CONSTRUCTION OF M_Tilda MATRIX.')
M_tilda=M;
uniform_vector=(1/m)*ones(m,1);
Uniform_matrix=repmat(uniform_vector, 1, size(M_tilda(:, ~c_not_null),2));
M_tilda(:, ~c_not_null)=Uniform_matrix;
size(M_tilda);
c_Mtilda=sum(M_tilda,1);
display(['Density of M_tilda: ', num2str(nnz(M_tilda)/(m*n))]);
display(['Sum of the columns of M tilda: ', num2str(sum(c_Mtilda))]);

figure(3)
spy(M_tilda)
title('Sparsity schema of M tilda')


%10
display(' ')
display('FIRST EIGENVALUE AND EIGENVECTOR OF M_Tilda APPROXIMATION.')
[lambda, x, iter] = power_method_hw(M_tilda);
rel_error_1=abs(lambda-eigs(M_tilda,1))/eigs(M_tilda,1);
display(['  Eigenvalue computed with Power method: ', num2str(lambda)])
display(['  Relative error with eigenvalue provided by eigs function: ', num2str(rel_error_1)])

[lambda_mu, x_mu, iter_mu] = power_method_with_shift(M_tilda, x, lambda, 100, 1e-10);
rel_error_2=abs(lambda_mu-eigs(M_tilda,1))/eigs(M_tilda,1);
display(['  Eigenvalue computed with Power method with shift, using the previous result as mu: ', num2str(lambda_mu)])
display(['  Relative error with eigenvalue provided by eigs function: ', num2str(rel_error_2)])

%12 -----------------------------------------------------------------------

display(' ')
display('CONSTRUCTION OF GOOGLE MATRIX A.')
A=M;
alpha=0.85;
delta=(1-alpha)/size(G,1);

A(:,c_not_null)=A(:,c_not_null).*alpha+delta; 
figure(4)
spy(A)  %--si può vedere che ci sono meno colonne sparse (infatt nnz= 1521*2500 = 3802500)
title('Sparsity schema of A - before columns cj')
%component dof A where cj=0
A(:, ~c_not_null)=Uniform_matrix;
figure(5)
spy(A)
title('Sparsity schema of A')
display(['Density of A: ', num2str(nnz(A)/(m*n))])
display(['Sum of the columns of A: ', num2str(sum(sum(A,1)))])

%13
% At, A^2t, A^3t, ... , A^kt --> If a transition matrix A is
% applied several times to a vector t, and A is a stochastic matrix, then
% the vector t will converge towards the stationary distribution of the
% markov chain represented by matrix A. This stationary distribution is an
% eigenvector of A corresponding to the eigenvalue 1.

%14
display(' APPROXIMATION OF FIRST EIGENVALUE AND EIGENVECTOR OF A.')
tic
[lambda_A, x_A, iter_A] = power_method_hw(A);
toc
[v1,l1]=eigs(A,1);
rel_error_lambda=abs(lambda-l1)/l1;
rel_error_vector=norm(x_A-(-v1))/norm(v1);
display(['  Eigenvalue computed with Power method: ', num2str(lambda_A)])
display(['  Relative error with eigenvalue provided by eigs function: ', num2str(rel_error_lambda)])
display(['  Relative error with eigenvector provided by eigs function: ', num2str(rel_error_vector)])

display(' ')
display('  Power method with shift:')
tic
[lambda_mu_A, x_mu_A, iter_mu_A] = power_method_with_shift(A, x_A, lambda_A, 100, 1e-10);
toc
rel_error_lambda=abs(lambda_mu_A-l1)/l1;
rel_error_vector=norm(x_mu_A-(-v1))/norm(v1);
display(['  Eigenvalue computed with Power method with shift, using the previous result as mu: ', num2str(lambda_mu_A,1e-05)])
display(['  Relative error with eigenvalue provided by eigs function: ', num2str(rel_error_lambda)])
display(['  Relative error with eigenvector provided by eigs function: ', num2str(rel_error_vector)])

display(' ')
display('Normalization of the components.')
x_mu_A=x_mu_A/sum(abs(x_mu_A));
display(['x_mu_A normalized: sum of components equal to ', num2str(sum(x_mu_A))])

%15new
display(' ')
display('PRESERVING SPARISTY OF A.')
d=c;
d(c_not_null)=1./d(c_not_null);
z=ones(m,1);
z(c_not_null)=delta;
z(~c_not_null)=1/m;

tic
[lambda_15, x_15, iter_15, A_15] = power_method_sparse(alpha,G,d,z);
toc
[v1,lambda_eigs_1]=eigs(A_15,1);
rel_error_lambda=abs(lambda_15-lambda_eigs_1)/lambda_eigs_1;
rel_error_vector=norm(x_15-(-v1))/norm(v1);
display(['  Eigenvalue computed with Power method: ', num2str(lambda_15)])
display(['  Relative error with eigenvalue provided by eigs function: ', num2str(rel_error_lambda)])
display(['  Relative error with eigenvector provided by eigs function: ', num2str(rel_error_vector)])

display(' ')
display('  Power method with shift:')
tic
[lambda_mu_15, x_mu_15, iter_mu_15, A_15] = power_method_shift_sparse(alpha,G,d,z, x_15, lambda_15, 100, 1e-10);
toc
rel_error_lambda=abs(lambda_mu_15-lambda_eigs_1)/lambda_eigs_1;
rel_error_vector=norm(x_mu_15-(-v1))/norm(v1);
display(['  Eigenvalue computed with Power method with shift, using the previous result as mu: ', num2str(lambda_mu_15)])
display(['  Relative error with eigenvalue provided by eigs function: ', num2str(rel_error_lambda)])
display(['  Relative error with eigenvector provided by eigs function: ', num2str(rel_error_vector)])

display(' ')
display('Normalization of the components.')
x_mu_15=x_mu_15/sum(abs(x_mu_15));
display(['x_mu_15 normalized: sum of components equal to ', num2str(sum(x_mu_15))])

%16 -- facoltativa

%17 -- Google Spectrum Theorem
display(' ')
display('GOOGLE SPECTRUM THEOREM')
display(' APPROXIMATION OF 2nd EIGENAVLUE AND EIGENVECTOR')
display(' Power method with deflation')
tic
[lambda_2, v_2, iter2] = power_deflation_hw(M_tilda, lambda_mu, x_mu);
toc
display(' Power method with shift')
tic
[lambda_mu_2, v_mu_2, iter_mu_2] = power_method_with_shift(M_tilda, v_2, lambda_2, 100, 1e-10);
toc
[v_eigs, lambda_eigs]=eigs(M_tilda,2);
v_eigs_2=v_eigs(:,2);
lambda_eigs_2=lambda_eigs(2,2);
rel_error_lambda2=abs(lambda_mu_2 - lambda_eigs_2)/(lambda_eigs_2);
display(['  Eigenvalue computed with Power method with deflation: ', num2str(lambda_mu_2)])
display(['  Eigenvalue computed with eigs: ', num2str(lambda_eigs_2)])
display(['  Relative error with eigenvalue provided by eigs function: ', num2str(rel_error_lambda2)])

display(' ')
display('Compare with the Lambda2 of A to check the ratio = alpha');
[lambda_2_A, v_2_A, iter2_A] = power_deflation_hw(A, lambda_mu_A, x_mu_A);
display(['Ratio Lambda2 A / Lamnda2 Mtilda: ', num2str(lambda_2_A/lambda_2)]);


%18 -- Exploit the information on the convergence
display(' ')
display('RATIO LAMBDA 2 / LAMBDA 1 FOR CONVERGENCE ANALYSIS')
%lambda_2/lambda_1 ratio
lambda_ratio=abs(lambda_2/lambda_mu_A);
lambda_ratio_eigs=(lambda_eigs_2/lambda_eigs_1);
display(['Custom computed lambdas ratio: ',num2str(lambda_ratio)])
display(['Ratio of the lambdas returned by function "eig": ',num2str(lambda_ratio_eigs)])


%19
display(' ')
display('RANKS ANALYSIS')
figure(6)
bar(x_mu_A)
title('Full list of ranks')
% saveas(gcf,'page_rank_vector.png');

[sortedValues, sortedIndices] = sort(x_mu_A, 'descend');
top_12_pages=sortedIndices(1:12);
top_12_ranks=sortedValues(1:12);
top_12_in_degree=r(top_12_pages);
top_12_out_degree=c(top_12_pages)';

T=table(top_12_pages,top_12_ranks,top_12_in_degree, ...
    top_12_out_degree, 'VariableNames',{'Page','Rank','In-degree','Out-degree'});

disp(T);
writetable(T, 'top_12_pages.csv');

figure(7)
bar(top_12_pages,top_12_ranks)
title('Ranks of the top 12 pages')
