function compatible = xcz4E(stem1, stem2)
l = length(stem1);
result = 0;
a = 0;
value1 = zeros(1, l);
value2 = zeros(1, l);
for i = 1:l
    if  stem1(i) == '(' 
        a = a+1;
    end
end
for i = 1:l
    if stem1(i) == '(' || stem1(i) == ')'
        value1(i) = 1;
    end
end
for i = 1:l
    value2(i) = 1;
end
for i = 1:l
    if stem2(i) == '('
        break;
    end
    value2(i) = 0;
end
for i = l:-1:1%%%%%%%%%%%%%for i = l:-1:1
    if stem2(i) == ')'
        break;
    end
    value2(i) = 0;
end
for i = 1:l
    result = result + bitand(value1(i), value2(i));
end
if result == 0 || result == a*2
    
    compatible = 1;
else
    compatible = 0;
end
for i=1:l
    if (stem1(1, i) == '(' || stem1(1, i) == ')') && (stem2(1, i) == '(' || stem2(1, i) == ')')
        compatible = 0;
    end
end
end