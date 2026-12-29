module MiniJSON

export parse_json, to_json

# ============================================================================
# Minimal, dependency-free RFC 8259 JSON Serializer & Parser for Julia stdlib
# ============================================================================

function write_escaped_string(io::IO, s::AbstractString)
    write(io, '"')
    for c in s
        if c == '"'
            write(io, "\\\"")
        elseif c == '\\'
            write(io, "\\\\")
        elseif c == '\b'
            write(io, "\\b")
        elseif c == '\f'
            write(io, "\\f")
        elseif c == '\n'
            write(io, "\\n")
        elseif c == '\r'
            write(io, "\\r")
        elseif c == '\t'
            write(io, "\\t")
        elseif UInt32(c) < 0x20
            write(io, "\\u", lpad(string(UInt32(c), base = 16), 4, '0'))
        else
            write(io, c)
        end
    end
    write(io, '"')
end

write_json(io::IO, ::Nothing) = write(io, "null")
write_json(io::IO, b::Bool) = write(io, b ? "true" : "false")
write_json(io::IO, s::AbstractString) = write_escaped_string(io, s)
write_json(io::IO, s::Symbol) = write_escaped_string(io, String(s))
write_json(io::IO, x::Integer) = print(io, x)

function write_json(io::IO, x::AbstractFloat)
    if isfinite(x)
        print(io, x)
    else
        write(io, "null")
    end
end

function write_json(io::IO, v::AbstractVector)
    write(io, '[')
    for i in eachindex(v)
        i != firstindex(v) && write(io, ',')
        write_json(io, v[i])
    end
    write(io, ']')
end

function write_json(io::IO, d::AbstractDict)
    write(io, '{')
    first_item = true
    for (k, val) in d
        !first_item && write(io, ',')
        first_item = false
        write_escaped_string(io, string(k))
        write(io, ':')
        write_json(io, val)
    end
    write(io, '}')
end

function write_json(io::IO, nt::NamedTuple)
    write(io, '{')
    first_item = true
    for (k, val) in pairs(nt)
        !first_item && write(io, ',')
        first_item = false
        write_escaped_string(io, String(k))
        write(io, ':')
        write_json(io, val)
    end
    write(io, '}')
end

function to_json(val)
    buf = IOBuffer()
    write_json(buf, val)
    return String(take!(buf))
end

# --- Recursive Descent JSON Parser ---

mutable struct ParserState
    bytes::Vector{UInt8}
    pos::Int
    len::Int
end

@inline function skip_ws!(st::ParserState)
    while st.pos <= st.len
        b = st.bytes[st.pos]
        if b == 0x20 || b == 0x09 || b == 0x0a || b == 0x0d
            st.pos += 1
        else
            break
        end
    end
end

function parse_json(text::AbstractString)
    bytes = Vector{UInt8}(codeunits(String(text)))
    st = ParserState(bytes, 1, length(bytes))
    val = parse_value!(st)
    skip_ws!(st)
    return val
end

function parse_value!(st::ParserState)
    skip_ws!(st)
    st.pos > st.len && error("Unexpected end of JSON input")
    b = st.bytes[st.pos]
    if b == UInt8('"')
        return parse_string!(st)
    elseif b == UInt8('{')
        return parse_object!(st)
    elseif b == UInt8('[')
        return parse_array!(st)
    elseif b == UInt8('t')
        st.pos + 3 <= st.len || error("Invalid literal in JSON")
        st.pos += 4
        return true
    elseif b == UInt8('f')
        st.pos + 4 <= st.len || error("Invalid literal in JSON")
        st.pos += 5
        return false
    elseif b == UInt8('n')
        st.pos + 3 <= st.len || error("Invalid literal in JSON")
        st.pos += 4
        return nothing
    else
        return parse_number!(st)
    end
end

function parse_string!(st::ParserState)
    st.pos += 1 # skip opening '"'
    buf = IOBuffer()
    while st.pos <= st.len
        b = st.bytes[st.pos]
        st.pos += 1
        if b == UInt8('"')
            return String(take!(buf))
        elseif b == UInt8('\\')
            st.pos <= st.len || error("Unterminated escape in JSON string")
            esc = st.bytes[st.pos]
            st.pos += 1
            if esc == UInt8('"'); write(buf, '"')
            elseif esc == UInt8('\\'); write(buf, '\\')
            elseif esc == UInt8('/'); write(buf, '/')
            elseif esc == UInt8('b'); write(buf, '\b')
            elseif esc == UInt8('f'); write(buf, '\f')
            elseif esc == UInt8('n'); write(buf, '\n')
            elseif esc == UInt8('r'); write(buf, '\r')
            elseif esc == UInt8('t'); write(buf, '\t')
            elseif esc == UInt8('u')
                st.pos + 3 <= st.len || error("Invalid unicode escape")
                hex_str = String(st.bytes[st.pos:st.pos+3])
                st.pos += 4
                write(buf, Char(parse(UInt32, hex_str, base = 16)))
            else
                write(buf, esc)
            end
        else
            write(buf, b)
        end
    end
    error("Unterminated JSON string")
end

function parse_number!(st::ParserState)
    start_idx = st.pos
    is_float = false
    while st.pos <= st.len
        b = st.bytes[st.pos]
        if (b >= UInt8('0') && b <= UInt8('9')) || b == UInt8('-') || b == UInt8('+')
            st.pos += 1
        elseif b == UInt8('.') || b == UInt8('e') || b == UInt8('E')
            is_float = true
            st.pos += 1
        else
            break
        end
    end
    num_str = String(st.bytes[start_idx:st.pos-1])
    if is_float
        return parse(Float64, num_str)
    else
        v = tryparse(Int64, num_str)
        return v !== nothing ? v : parse(Float64, num_str)
    end
end

function parse_array!(st::ParserState)
    st.pos += 1 # skip '['
    arr = Any[]
    skip_ws!(st)
    if st.pos <= st.len && st.bytes[st.pos] == UInt8(']')
        st.pos += 1
        return arr
    end
    while true
        push!(arr, parse_value!(st))
        skip_ws!(st)
        st.pos <= st.len || error("Unterminated JSON array")
        b = st.bytes[st.pos]
        st.pos += 1
        if b == UInt8(']')
            return arr
        elseif b != UInt8(',')
            error("Expected ',' or ']' in JSON array")
        end
    end
end

function parse_object!(st::ParserState)
    st.pos += 1 # skip '{'
    obj = Dict{String, Any}()
    skip_ws!(st)
    if st.pos <= st.len && st.bytes[st.pos] == UInt8('}')
        st.pos += 1
        return obj
    end
    while true
        skip_ws!(st)
        st.bytes[st.pos] == UInt8('"') || error("Expected string key in JSON object")
        key = parse_string!(st)
        skip_ws!(st)
        st.bytes[st.pos] == UInt8(':') || error("Expected ':' in JSON object")
        st.pos += 1
        obj[key] = parse_value!(st)
        skip_ws!(st)
        st.pos <= st.len || error("Unterminated JSON object")
        b = st.bytes[st.pos]
        st.pos += 1
        if b == UInt8('}')
            return obj
        elseif b != UInt8(',')
            error("Expected ',' or '}' in JSON object")
        end
    end
end

end # module MiniJSON
