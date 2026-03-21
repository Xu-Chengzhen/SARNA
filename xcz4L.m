function [E,Eh,Ec,Ei] = xcz4L(stem,hairpinlist,A,B,C,D)%计算环能量
%stem ='((((.(((((((DDxxxxxxxxxxxxxxxxxxxxxxDDDDDDDxxxxxxxxxxxxx)))))))....))))DDDDDDDDDxxxxxxxxxxxxxxxxQ';

%stem ='QQ((((DDDDDDDDDDDxxxxxxxxxxxxxxDDDDDDDDDDDD(((((((((....xxxxxxxxxxxxxxxxxxxx.)))..)))))).....))))';

%s ='UCGGCGGUGGGGGAGCAUCUCCUGUAGGGGAGAUGUAACCCCCUUUACCUGCCGAACCCCGCCAGGCCCGGAAGGGAGCAACGGUAGGCAGGACGUC'; 
% hairpinlist=[ 6 23 26 2 18 31;
%               3 53 65 11 51 67;
%               3 83 94 10 81 9];

% hairpinlist=[ 9    23    28     4    15    36
%               3    46    54     7    44    56
%               3    83    94    10    81    96];
%           
% hairpinlist=[ 6	23	26	2	18	31
%               3	59	74	14	57	76];

[u, v] = size(stem);
[m,n] = size (hairpinlist);

len = v;         
Ei = 0;
Ec = 0;
Ex = zeros(1,m);
Eh = 0;
for i=1:m   
    Ex(1,i)= B(hairpinlist(i,4),2);
    Eh = Ex(1,i)+Eh;%计算发夹环能量Eh
end

%%%%%%%%%%%%%%%%%%%%%%%%%%
leftkuo = 0;
leftdian = 0;
rightdian=0;
rightkuo=0;
neinum = 0;
tunum = 0;
for j = 1:m
    N=hairpinlist(j,5)-1;
    k = hairpinlist(j,6)+1;
    while k<len && N>1
        if N==0
            break
        end
        if k==len+1
            break
        end
        if stem(N) == 'x'
            break
        end
        if stem(k) == 'x'
            break
        end
        if stem(N) == 'D'
            break
        end
        if stem(k) == 'D'
            break
        end
        if stem(N) == 'Q'
            break
        end
        if stem(k) == 'Q'
            break
        end
        
         [leftdian,rightdian,leftkuo,rightkuo,M,K] = xcz4L_1(stem,N,k);
         if leftkuo==rightkuo
             if isequal(leftdian,0)==0&&isequal(rightdian,0)==0 %左右都有点，表示内环，计算内环自由能
                 neinum = leftdian + rightdian;
                 if neinum>24
                     neinum=24;
                 end
                 Ex = 0;
                 Ex = D(neinum,2);
                 Ei = Ei + Ex;
             else %左右有一方有点，表示凸环，计算凸环自由能
                 tunum = leftdian + rightdian;
                 if tunum>31
                     tunum=31;
                 end
                 if tunum<1
                     tunum=0;
                 end
                 Ex = 0;
                 Ex = C(tunum,2);
                 Ec = Ec + Ex;
             end
             if N==1||K==len
                 break
             end
             N=M-1;
             k=K+1;
         end
         if leftkuo>rightkuo%左边括号大于右边括号，代表右边有凸环，左边是两个茎区连续的配对，右侧有断开
             if isequal(leftdian,0)==0&&isequal(rightdian,0)==0 %左右都有点，表示内环，计算内环自由能
                 neinum = leftdian + rightdian;
                 if neinum>24
                     neinum=24;
                 end
                 Ex = 0;
                 Ex = D(neinum,2);
                 Ei = Ei + Ex;
             else %左右有一方有点，表示凸环，计算凸环自由能
                 tunum = leftdian + rightdian;
                 if tunum>31
                     tunum=31;
                 end
                 Ex = 0;
                 Ex = C(tunum,2);
                 Ec = Ec + Ex;
             end
             if N==1||K==len
                 break
             end
             N=M-1+leftkuo-rightkuo;%指针指向与右侧配对位置的左侧碱基
             k=K+1;
         end
         if leftkuo<rightkuo%右边括号大于左边括号，代表左边有凸环，右边是两个茎区连续的配对，左侧有断开
             if isequal(leftdian,0)==0&&isequal(rightdian,0)==0 %左右都有点，表示内环，计算内环自由能
                 neinum = leftdian + rightdian;
                 if neinum>24
                     neinum=24;
                 end
                 Ex = 0;
                 Ex = D(neinum,2);
                 Ei = Ei + Ex;
             else %左右有一方有点，表示凸环，计算凸环自由能
                 tunum = leftdian + rightdian;
                 if tunum>31
                     tunum=31;
                 end
                 Ex = 0;
                 Ex = C (tunum,2);
                 Ec = Ec + Ex;
             end
             if N==1||K==len
                 break
             end
             N=M-1;
             k=K+1+leftkuo-rightkuo;%指针指向与左侧配对位置的右侧碱基
         end
    end
end
E=0;
E=Eh+Ec+Ei;
end
