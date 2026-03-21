function [hairpinlist] = xcz4J1(stem)%建立发夹环的列表
 %stem ='((((.(((((((..(((((((((....))))))))).......(((.......))))))))))....)))).........(((..........))).';
 %stem =' ..((((((((((((...))))))))(((((..........)))))..(((((((..(((..............))).....))))))).....))))';

 len = length(stem);
 hairpinlist = zeros(1,6);
 i=1;
 f=1;
 d=1;   
 while d~= 0 
     [a,b,c,d,e,f]=xcz4J(f,stem);
     hairpinlist(i,1)=a;
     hairpinlist(i,2)=b;
     hairpinlist(i,3)=c;
     hairpinlist(i,4)=d;
     hairpinlist(i,5)=e;
     hairpinlist(i,6)=f;
     i=i+1;
 end
 i=i-1;
 
 for j = 1:i
     if hairpinlist(j,4)==0
         hairpinlist(j,:) = [];
     end
  
 end
 %disp(hairpinlist);
 

 
 
 
 
end
