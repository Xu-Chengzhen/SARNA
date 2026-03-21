function [i,j] = xcz4N(P,Q)
i = 0;
j= 0;
switch P
    case 'AU' %%%%%%11111
        if Q =='AU'
            i =1;
            j = 1;
        end
        if Q =='UA'
            i =1;
            j = 2;
        end
        if Q =='GC'
            i =1;
            j = 3;
        end
        if Q =='CG'
            i =1;
            j = 4;
        end
        if Q =='GU'
            i =1;
            j = 5;
        end
        if Q =='UG'
            i =1;
            j = 6;
        end
    case 'UA'
        if Q =='AU'
            i =2;
            j = 1;
        end
        if Q =='UA'
            i =2;
            j = 2;
        end
        if Q =='GC'
            i =2;
            j = 3;
        end
        if Q =='CG'
            i =2;
            j = 4;
        end
        if Q =='GU'
            i =2;
            j = 5;
        end
        if Q =='UG'
            i =2;
            j = 6;
        end
    case 'GC'
        if Q =='AU'
            i =3;
            j = 1;
        end
        if Q =='UA'
            i =3;
            j = 2;
        end
        if Q =='GC'
            i =3;
            j = 3;
        end
        if Q =='CG'
            i =3;
            j = 4;
        end
        if Q =='GU'
            i =3;
            j = 5;
        end
        if Q =='UG'
            i =3;
            j = 6;
        end
     case 'CG'
        if Q =='AU'
            i =4;
            j = 1;
        end
        if Q =='UA'
            i =4;
            j = 2;
        end
        if Q =='GC'
            i =4;
            j = 3;
        end
        if Q =='CG'
            i =4;
            j = 4;
        end
        if Q =='GU'
            i =4;
            j = 5;
        end
        if Q =='UG'
            i =4;
            j = 6;
        end
     case 'GU'
        if Q =='AU'
            i =5;
            j = 1;
        end
        if Q =='UA'
            i =5;
            j = 2;
        end
        if Q =='GC'
            i =5;
            j = 3;
        end
        if Q =='CG'
            i =5;
            j = 4;
        end
        if Q =='GU'
            i =5;
            j = 5;
        end
        if Q =='UG'
            i =5;
            j = 6;
        end
    case 'UG'
        if Q =='AU'
            i =6;
            j = 1;
        end
        if Q =='UA'
            i =6;
            j = 2;
        end
        if Q =='GC'
            i =6;
            j = 3;
        end
        if Q =='CG'
            i =6;
            j = 4;
        end
        if Q =='GU'
            i =6;
            j = 5;
        end
        if Q =='UG'
            i =6;
            j = 6;
        end
end