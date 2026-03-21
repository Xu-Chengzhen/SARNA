function [stem, count] = xcz4C(r, c, M)
[m, n] = size(M);
for i=1:m
    stem(i) = '.';
end
count = 0;
while M(r, c) == 1  %计数count，c是行，r是列
    count = count + 1;
    r = r - 1;
    c = c + 1;
    if r < 1
        break;
    end
    if c > n
        break;
    end
end
if count > 2
    for i=0:count
        if (r+i) > 0 && (c-i) < (n+1)
            if M(r+i, c-i) == 1
                stem(c-i) = ')';
                stem(r+i) = '(';
            end
        end
    end
end
end

