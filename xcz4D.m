function [stem, index] = xcz4D(stems)
stem = '.';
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
%print(scores(1,1));
max = zeros(1, 2);
index = 0;
for i = 1:m  
    if max(1, 1) < scores(i, 1)
        max(1,:) = scores(i, :);
        index = i;
    elseif max(1, 1) == scores(i, 1)
            if max(1, 2) < scores(i, 2)
                max(1,:) = scores(i, :);
                index = i;
            end
    end
end
stem = stems(index, :);
end

