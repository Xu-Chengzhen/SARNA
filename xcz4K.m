function [x,hairpinlist] = xcz4K(stem)%建立凸环内环列表
% stem ='((((.(((((((..(((((((((....))))))))).......(((.......))))))))))....)))).........(((..........))).';
%stem ='..(((((.(((((....))))).(((((((...........)))))))..........))))).((((((...........)))..........)))';

% stem ='..((((...........((((((..))))))............(((((((((....(((..............))).)))..)))))).....))))';
 len = length(stem);
% hairpinlist=zeros(1,1);
 hairpinlist = xcz4J1(stem);
[m, n] = size(hairpinlist);
 for i=m:-1:1
     start = hairpinlist(i,5);
     end1 = hairpinlist(i,6);
     stem(start:end1) = 'x';
 end

 %%%%%%%%%%%加入判断多分支环的建立
%%%%情况： 两个发夹环之间只有点：
diannum = 0;
for j = 1:m-1
    for i = (hairpinlist(j,6)+1):(hairpinlist(j+1,5)-1)
        if i == len
            break
        end
        if stem(i) == '.'
           diannum = diannum + 1;
        end
        if diannum == hairpinlist(j+1,5)-hairpinlist(j,6)-1
         %%%%%都是点
           for k = (hairpinlist(j,6)+1):(hairpinlist(j+1,5)-1) 
           stem(k) = 'D';
           end
           for k = hairpinlist(j,5)-1:-1:1
                if stem(k) == '.'
                   stem(k) = 'D';
                else
                   break
                end
           end
           for k = hairpinlist(j+1,6)+1:len
                if stem(k) == '.'
                   stem(k) = 'D';
                else
                   break
                end
           end
       end
    end  
    diannum = 0;
end
 %%%%%%%%%%%%%%%多分支环之间的另一种情况：xxxxxxxxxx)))))))....)))).........xxxxxxxxxx...
 if m>1 %%说明有多个发夹环，则可能产生多分支环 %%%%
     mmend = 0;
     for j = 1:m-1
         for i =(hairpinlist(j,6)+1):(hairpinlist(j+1,5)-1)
            if stem(i) == '.' && (stem(i-1) == ')'||stem(i-1) == 'x')%&& mmend == 0
                for k = i:(hairpinlist(j+1,5))
                    if mmend == 1
                        break
                    end
                    if stem(k) == ')'
                        break
                    elseif stem(k) == '.'
                            continue;
                    elseif  (stem(k) == '(')||(stem(k) == 'x')
                        %%%找到多分支环 做标记
                        for l =(k-1):-1:1
                            if stem(l) == '.'
                                stem(l) = 'D';
                            else 
                                mmend = 1;
                                break;
                            
                            end
                        end
                        %%%%%%%%%
                    end
                end
                
            end
                
         end
        mmend = 0; 
     end  
    % 
 end  
  %%%%%%%%发夹环前的多分支环
  for j = 1:m-1
      zuokuonum = 0;
      youkuonum = 0;
     for i =(hairpinlist(j,6)+1):(hairpinlist(j+1,5)-1) 
         if stem(i) == 'D'%%%找到两发夹环之间的多分支环的起始位置
             for k = i:-1:1  %找多分支环左侧有多少的右括号
                 if stem(k) == 'x'
                     break
                 end
                 if stem(k) == ')'
                     youkuonum = youkuonum +1;
                 end
             end
             for l = hairpinlist(j,5)-1:-1:1  %%%%再找左边对应的多少括号之前是点
                 if stem(l) == 'x'
                     break
                 end
                 if stem(l) =='('
                     zuokuonum = zuokuonum +1;
                 end
                 if zuokuonum == youkuonum %%%%找到对应处
                     for a = l:-1:1%%%%%%%%%
                         if stem(a) =='.'
                             stem(a) = 'D';
                         else
                             break
                         end
                     end
                 end  
             end                 
         end
     end
  end
  
  %%%%%%%%%%%%%%发夹环后的多分支环
  for j = 1:m-1
      zuokuonum = 0;
      youkuonum = 0;
     for i =(hairpinlist(j,6)+1):(hairpinlist(j+1,5)-1) 
         if stem(i) == 'D' && stem(i-1) == 'D' && stem(i+1)~= 'D' %%%找到两发夹环之间的多分支环的结束位置
             for k = i+1:len  %找多分支环you侧有多少的zuo括号
                 if stem(k) == 'x'
                     break
                 end
                 if stem(k) == '('
                     zuokuonum = zuokuonum +1;
                 end
             end
             for l = hairpinlist(j+1,6)+1:len  %%%%再找you边对应的多少括号之hou是点
                 if stem(l) == 'x'
                     break
                 end
                 if stem(l) ==')'
                     youkuonum = youkuonum +1;
                 end
                 if youkuonum == zuokuonum %%%%找到对应处
                     for a = l+1:len
                         if stem(a) =='.'
                             stem(a) = 'D';
                         else
                             %%%%发夹环标记结束  要跳出 进来的条件是左右括号相等 现在把条件弄掉
                             zuokuonum = zuokuonum +1;
                             break
                         end
                     end
                 end  
             end                 
         end  
     end
  end
 %%%%%%%%%%%%%%%%%%多分支环标记结束
 %%%%%%标记游离碱基
 for i = 1:len
     if stem(i) == '.'
         stem(i) = 'Q';
     else
         break;
     end
 end
 for i = len:-1:1
     if stem(i) == '.'
         stem(i) = 'Q';
     else
         break;
     end
 end
 %%%%%%%%%%%%
x=stem;



 
 
