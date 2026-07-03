function result = fun_prox(vector, step, penalty)
%proximal function
temp1 = step * penalty;
temp2 = norm(vector);
if temp2 > temp1
    result = (1 - temp1 / temp2) * vector;
else
    result = 0 * vector;
end
end