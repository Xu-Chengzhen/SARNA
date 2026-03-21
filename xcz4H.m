function [merge,rank1] = xcz4H(stem, rank, rank2)
[m, n] = size(rank);
rank1(1,:)=stem;
[b,~]=size(rank2);
c=[];
a=1;
for i=1:b
    for j=1:m
        if rank2(i,:)==rank(j,:)
            c(a)=j;
            a=a+1;
        end
    end
end
if isempty(c)==0
    rank(c,:)=[];
end
            
[m, n] = size(rank);
a=2;
for i = 1:m %%%4:m
    compatible = xcz4E(stem, rank(i, :));
    if compatible == 1
        for j = 1:n
            if rank(i, j) == '(' || rank(i, j) == ')' 
                stem(1, j) = rank(i, j);
            end
        end
        rank1(a,:)=rank(i, :);
        a=a+1;
    end
    
    
end
merge = stem;
end
