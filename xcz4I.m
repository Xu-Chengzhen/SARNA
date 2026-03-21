function rank = xcz4I(stems)
[m, n] = size(stems);
scores = zeros(m, 2);
for i = 1:m
    starts = 0;
    ends = 0;
    for j = 1:n
        if stems(i, j) == '('
            scores(i, 1) = scores(i, 1) + 1;
            starts = starts + j;
        end
        if stems(i, j) == ')'
            ends = ends + j;
        end
        scores(i, 2) = ends - starts;
    end
end
stem_temp = [stems scores];
rank = sortrows(stem_temp, -(n+1));
for i=1:m
    for j=i+1:m
        if rank(i,n+1) == rank(j, n+1) && rank(i,n+2) < rank(j, n+2)
             a = rank(i, :);
             rank(i, :) = rank(j, :);
             rank(j, :) = a;
        end
    end
end

%rank(:,n+2)=97;
rank(:, n+2)=[];
rank(:, n+1)=[];
end

