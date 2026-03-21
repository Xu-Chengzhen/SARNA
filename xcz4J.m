function [mkey,xl,xr,hairpinnum,hairstart,hairend] = xcz4J(f,stem)
 %stem ='((((.(((((((..(((((((((....))))))))).......(((.......))))))))))....)))).........(((..........))).';
%stem =' ..((((((((((((...))))))))(((((..........)))))..(((((((..(((..............))).....))))))).....))))';
 %f=40;
len = length(stem)-1;
% A = xlsread('power.xls');
key=0;
%x=0;
for i=f:len
    if i == 1 
        break;
    end
    
    if stem(i) =='.'&& stem(i-1) == '('
        break;
    end
end
f=i;
    
 for i = f:len
     if stem(i) =='.'&& i~=len
         
         if stem(i+1) == '.'
             key=key+1;
         elseif stem(i+1) == '('
             key=0;
             continue;
         elseif stem(i+1)  ==')'
            i=i+1;
             break;           
         end  
     end
 end
 if key~=0
     key=key+1;
 end
 x = i-key-1;
 xr=x+key+1;
 xl=x;
 %lastnum=i;
 keyl=1;
 for i = xl:-1:1  %%向左遍历
     %disp(xl);  
     if i == 1
         break;
     end
     if stem(i-1) == '('
         keyl = keyl+1;
     else     
         break;
     end
 end
 keyr = 1;
 for i = xr:len  %%向右遍历    
     if i == len
         break
     end
      if stem(i+1)==')'
          keyr = keyr+1;
      else 
          break;
      end      
 end
 mkey = keyl;
 if keyl ~= keyr
     if keyl<keyr
         mkey = keyl;
     else
         mkey = keyr;
     end
 end
 hairpinnum = xr-xl-1;
 hairstart = xl-mkey+1;
 hairend = xr+mkey-1;
 %lastnum=lastnum+mkey;

end