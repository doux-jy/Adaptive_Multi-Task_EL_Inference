function value = fun_log(matrix, N)
%surrogate log function
location = matrix < 1/N;
value = log(matrix);
value(location) = log(1/N) - 1.5 + 2*N*matrix(location) - 0.5*N^2*matrix(location).^2;
end