function match = xcz4B(a, b)
match = 0;
switch a
    case 'A'
        if b == 'U' || b == 'T'
            match = 1;
        end
    case 'C'
        if b == 'G'
            match = 1;
        end
    case 'G'
        if b == 'C' || b == 'U' || b == 'T'
            match = 1;
        end
    case 'U'
        if b == 'A' || b == 'G'
            match = 1;
        end
    case 'T'
        if b == 'A' || b == 'G'
            match = 1;
        end
    otherwise
         match = 0;
end
end

