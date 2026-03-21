function [rank1,s,merge,E] = xcz4Demo(s)
%s ='UCGGCGGUGGGGGAGCAUCUCCUGUAGGGGAGAUGUAACCCCCUUUACCUGCCGAACCCCGCCAGGCCCGGAAGGGAGCAACGGUAGGCAGGACGUC'; 
%'改变碱基序列需先改变此处';
%s = 'GGCGGUUGCAGGUCUGCACCGCC';
%s = 'GGCCCCAUCGUCUAGCGGUUAGGACGCGGCCCUCUCAAGGCCGAAACGGGGGUUCGAUUCCCCCUGGGGUCACCA';
%s='gGCUGGACUCGUACUUCGGUACUGGAGAAACAGCC';%内环和凸环
s='CCAGGUUGAUUCUGCCUGAUAUGUGUGCUAGCGUCAAAGAUUUAGCCAUGCAUGCUUUUCGAACCCUCGUGGGGAGAGGCGGAUAGCUCAGUAAUACAGUUACAACAUAAGCUGCGUGUGUGGAUAACCUUGUUAAGAUAAGGCUAAGACUUAGCGUGUCGCACUUUUGUGAAGAAAGGCGACUUGAGCAGCAUUGGUUUCUGACCUAUCAGUUAGUAUGUUCUGUAAGGGAGAACAUAGACUAUGACGGGUAACGGGGGAUGCACGUCUGAUACCGGAGAGGAAGCCUUAGAGACAGCUUUCACGUCCAAGGAUGGCAGCAGGCGCGAAACUUACCCAAUUGUUUUUUGUGACAGAGGUAGUUAUGACGUAUUCUUUAGAGAGAGACCUUGUUAGACAUGGUCCAUAGCGACUGGAGGGCAAGUCUGGUGCCAGCAGCCGCGGUAAUUCCAGCUCCAGUAGUGCAUAUAC';
%s='GGCCGGCAUGGUCCCAGCCUCCUCGCUGGCGCCGGCUGGGCAACACCAUUGCACUCCGGUGGCGAAUGGGAC';%假结
%(((((((...[[[[[[(((.[[.....))))))))))]]....((((..........)))).....]]]]]]
A = xlsread('power.xls');
B = xlsread('hairpinpower.xls');
C = xlsread('convexpower.xls'); 
D = xlsread('innerpower.xls'); 

M = xcz4A(s);
[m, n] = size(M);
ir = 3;
ic = 5;
rr = ir;
rc = ic;
total = 0;
while ir < m && ic < n
    rr = ir;
    rc = ic;
    while rr > 0 && rc < n
        [stem, count] = xcz4C(rr, rc, M);
        if count > 2
            total = total + 1;
            stems(total,:) = stem;
        end
        rr = rr - count - 1;
        rc = rc + count + 1;
    end
    rr = ir;
    rc = ic + 1;
    while rr > 0 && rc < n
        [stem, count] = xcz4C(rr, rc, M);
        if count > 2
            total = total + 1;
            stems(total,:) = stem;
        end
        rr = rr - count - 1;
        rc = rc + count + 1;
    end
    ir = ir + 1;
    ic = ic + 1;
end
[stem, index] = xcz4D(stems);

%%%%这里通过约束函数对发夹环的限制  在茎区池中将小于三个未配对的碱基 向外拓展一位  防止产生错误解
[stema,stemb] = size(stems);
k = 0;
l = 0;
num = 0;
logos = 0;
for i = 1:stema
   for j = 1:stemb
      if stems(i,j) == '(' && logos == 0
          for k = j:stemb
             if stems(i,k) == '.' && stems(i,k-1) == '('
                for l = k:stemb
                   if stems(i,l) == '.'
                       num = num + 1;
                   else
                       if num == 2
                          stems(i,k-1) = '.';
                          stems(i,k+2) = '.';
                          num = 0;
                          logos = 1;
                       end
                       break
                   end
                end
             end
          end
      end
      if j == stemb 
         logos = 0; 
         num = 0;
      end
   end
end
%%%%
rank = xcz4I(stems);%%%%rank是排好序的茎区池
[m, ~] = size(rank);
j=1;
[merge,rank1] = xcz4H(stem, rank,[]);%%合并可兼容的茎区,形成初始解
stems_rank = rank;
%模拟退火过程
n=length(s); %
T=100*n;     %初始温度
L=40;       %马尔科夫链的长度
K=0.6;      %衰减参数
l=1;        %统计迭代次数
[E] = xcz4L_M(merge,s,rank1,A,B,C,D);
E_1(1)=E;
disp(merge)
fprintf('第1回最优自由能：%6.2f\n',E)
Z=[];
z=0;
while T>0.001  %%多次迭代扰动，温度降低前多次试验，设定停止温度为0.01
    merge11(1,:)=merge;
    for i=1:L
        [E1] = xcz4L_M(merge,s,rank1,A,B,C,D);  %%计算自由能
        %%产生随机扰动   %%随机删除部分茎区，并重新选择茎区合并
        [a,~]=size(rank1);
        rank2=rank1;
        rank3=rank1;
        merge2=merge;
        E3=E1;
        X=rand(1,a);
        Y=[];
        b=1;
        if a>=2
            for j=1:a
                if X(j)>=0.5%每个茎区按照0.5的概率进行删除
                    Y(b)=j;
                    b=b+1; 
                end
            end
            b=b-1;
            rank2(Y,:)=[];
%            b=b+1;
            if a-b>=2
            [merge1,rank3] = xcz4H(rank2(1,:), rank2,[]);%%合并可兼容的茎区
            [merge1,rank3] = xcz4H(merge1, rank,rank1);%%合并可兼容的茎区
            end
            if (a-b)==1
                [merge1,rank3] = xcz4H(rank2(1,:), rank,rank1);%%合并可兼容的茎区
            end
            if (a-b)==0
                [merge1,rank3] = xcz4H(rank(1,:), rank,rank1);%%合并可兼容的茎区
            end
        end
        if a==1
            rank2(end,:)=[];
            if rand(1)>=0.5
                [merge1,rank3] = xcz4H(rank(2,:), rank,rank1);%%合并可兼容的茎区
            else
                [merge1,rank3] = xcz4H(rank(3,:), rank,rank1);%%合并可兼容的茎区
            end
        end
        [a,~]=size(rank2);
        rank2=[rank2;rank3];
        rank2(a+1,:)=[];
        [E2] = xcz4L_M(merge1,s,rank2,A,B,C,D); %%计算自由能
        delta_e=E2-E1;%%新老能量的差值，
        if delta_e<0 
            merge=merge1;  %%新好于旧，用新替代旧
            rank1=rank2;
            E1=E2;
            merge11(i,:)=merge;
        end
            if delta_e>=15
               merge=merge; 
               rank1=rank1;
               E1=E1;
               merge11(i,:)=merge;
            end
            if delta_e<15&&delta_e>=0
                if exp(-delta_e/(0.1*T))>rand()  %%%以一定概率选择是否接受
                merge=merge1;
                rank1=rank2;
                E1=E2;
                merge11(i,:)=merge;
                end
            end
            if isempty(rank1)==1
                merge=merge2; 
               rank1=rank3;
               E1=E3;
               merge11(i,:)=merge;
            end      
        
        %%产生随机扰动2  %%随机选择某点变异。
        rank2=rank1;
        if rand>0.95  %按0.02的概率进行变动 
            [m,~]=size(rank2);
            n=randi(m);
              [c,d] = size(rank2(n,:));
               for j = 1:d
                  if rank2(n,j) == '('
                     rank2(n,j) = '.';
                     break;
                  end
               end
               for k = d:-1:1
                   if rank2(n,k) == ')'
                       rank2(n,k) = '.';
                       break;
                   end
               end
 
            merge1 = xcz4H(rank2(1,:), rank2,[]);%%变异后 再判断一次  能否相容性添加
%             if merge1==merge
%                 break;
%             end
            [E2] = xcz4L_M(merge1,s,rank2,A,B,C,D); %%计算
        delta_e=E2-E1;%%差值，能量
        if delta_e<0 
            merge=merge1;  %%新好于旧，用新替代旧
            rank1=rank2;
                E1=E2;
                merge11(i,:)=merge;
        end
        if delta_e>=15
               merge=merge; 
               rank1=rank1;
               E1=E1;
               merge11(i,:)=merge;
        end
        if delta_e<15&&delta_e>=0
            if exp(-delta_e/(0.1*T))>rand()  %%%以一定概率选择是否接受
                merge=merge1;
                rank1=rank2;
                E1=E2;
                merge11(i,:)=merge;
            end
        end
        
        end
        Z(i,l)=E1;
    end
     [E_1(l),W]=min(Z(:,l));
     merge=merge11(W,:);
     l=l+1;          %迭代次数加1
%    [E] = xcz4L_M(merge,s,stems);  %%计算新能量
   
    %%%温度不断下降
    T=T*K;
    disp(merge)
    fprintf('第%8.0f轮最优自由能：%6.2f\n',l,E_1(l-1))
end

figure(1);
plot(1:(l-1),E_1);
xlabel('迭代大次数');
ylabel('结构自由能值');
title('自由能进化曲线');
E=min( E_1)

figure(2);
Z=Z(:);
plot(1:(l-1)*L,Z);
xlabel('迭代小次数');
ylabel('结构自由能值');
title('自由能进化曲线');
end

