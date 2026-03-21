function [EStem] = xcz4O(stems,s,A)%计算stems茎区池里所有能量
% s ='UCGGCGGUGGGGGAGCAUCUCCUGUAGGGGAGAUGUAACCCCCUUUACCUGCCGAACCCCGCCAGGCCCGGAAGGGAGCAACGGUAGGCAGGACGUC'; 

% stems是RNA二级结构对应的茎区池，A是碱基堆积自由能表
S = stems;
[m,n] = size(stems);
stemlist = zeros(m,3);
%%%%%%从左边开始遍历 左边的起始点和数目
key = 0;
for j = 1:m 
    for i = 1:n
        if stems(j,i) == '('
            stemlist(j,1) = i;%%%%茎区起始位置      
            for k = i:n
                if stems(j,k) == '('
                    key = key+1;
                else
                    stemlist(j,2) = key;%%%%%茎区左边的数目
                    break;   
                end
            end
        end
        if stemlist(j,2)~=0
            break
        end
    end 
    key = 0;  
end
%%%%%%从头遍历到右边 右边的终止点和数目
for j = 1:m     
    for i = n:-1:1
        if stems(j,i) == ')'
            stemlist(j,3) = i;%%%%茎区终止位置              
            break
        end
    end   
end
%%%%%%%%%%%%根据stemlist表格计算每个茎区的能量
EStem = zeros(m,1);
EStemx = 0;
for j = 1:m
    S1 = zeros(1,stemlist(j,2));
    S1(1,:) = s(stemlist(j,1):(stemlist(j,1)+stemlist(j,2)-1));
    
    S2 = zeros(1,stemlist(j,2));
    S2(1,:) = s((stemlist(j,3)-stemlist(j,2)+1):stemlist(j,3));
    S2 = fliplr(S2);%矩阵左右翻转
    M = char(S1);
    N = char(S2);
    [a,b] = size(M);
    for i= 1:b-1
        P = [M(1,i),N(1,i)];
        Q = [M(1,i+1),N(1,i+1)];
        [k,l] = xcz4N(P,Q);
        EStemx = A(k,l)+EStemx;
    end
    EStem(j,1) = EStem(j,1)+ EStemx;
    EStemx = 0;        
end
b =0;
for i = 1:length(EStem)
    b = b+EStem(i);
end
EStem = b;
end

%%%%%%%stemlist 的 第一列是开始位置 第二列是个数  第三列是终止位置

