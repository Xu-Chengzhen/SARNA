function [leftdian,rightdian,leftkuo,rightkuo,M,K] = xcz4L_1(stem,N,k)
M=0;
K=0;
leftdian=0;
leftkuo=0;
rightdian=0;
rightkuo=0;
len=length(stem);
   %%%计算左边的点和括号
   for i = N:-1:1
       if stem(i) == 'x'
          break
       end
       if stem(i) == 'Q'
           break
       end
       if stem(i) == 'D'
           break
       end
       if stem(i) == '.'
           stem(i) = 'R';
           leftdian = leftdian + 1;
           M=i;
       end
       if stem(i) == '('
           leftkuo = leftkuo + 1;
           M=i;
       end 
       if i>1 && stem(i) == '('&& stem(i-1) == '.'
           break
       end
       
   end
    for j = k:len
       if stem(j) == 'x'
          break
       end
       if stem(j) == 'Q'
           break
       end
       if stem(j) == 'D'
           break
       end
       if stem(j) == '.'
           stem(j) = 'R';
           rightdian = rightdian + 1;
           K=j;
       end
       if stem(j) == ')'
           rightkuo = rightkuo + 1;
           K=j;
       end 
       if j<len && stem(j) == ')'&& stem(j+1) == '.'
           break
       end
    end
end