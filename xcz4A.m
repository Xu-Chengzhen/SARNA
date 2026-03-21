function matrix4S = xcz4A(s)
l = length(s);
matrix4S = zeros(l, l);
for i = 1:l
    for j = 1:l
        if (j - i) > 2 
            matrix4S(i, j) = xcz4B(s(i), s(j)); 
        end
    end
end
return;
end