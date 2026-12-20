package samtools

import (
	"fmt"
	"math"
	"regexp"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// compileRecordFilter parses an htslib filter once before the alignment scan.
func compileRecordFilter(expr string, h *sam.Header) (func(*sam.Record) (bool, error), error) {
	p := recordFilterParser{input: expr, header: h}
	term, err := p.expression(1, 0)
	if err != nil {
		return nil, fmt.Errorf("invalid alignment filter at byte %d: %w", p.pos, err)
	}
	if p.remaining() != "" {
		return nil, fmt.Errorf("unexpected alignment filter text at byte %d: %q", p.pos, p.input[p.pos:])
	}
	return func(r *sam.Record) (bool, error) {
		value, err := term.evaluate(r)
		if err != nil {
			return false, fmt.Errorf("evaluating alignment filter on read %q: %w", r.QName, err)
		}
		return value.truth(), nil
	}, nil
}

type recordFilterParser struct {
	input  string
	pos    int
	header *sam.Header
}

type filterTerm struct {
	literal filterValue
	run     func(*sam.Record) (filterValue, error)
}

func (t filterTerm) evaluate(r *sam.Record) (filterValue, error) {
	if t.run != nil {
		return t.run(r)
	}
	return t.literal, nil
}

func (p *recordFilterParser) remaining() string {
	rest := strings.TrimLeft(p.input[p.pos:], " \t\r\n")
	p.pos = len(p.input) - len(rest)
	return rest
}

func (p *recordFilterParser) consume(ch byte) bool {
	if rest := p.remaining(); len(rest) > 0 && rest[0] == ch {
		p.pos++
		return true
	}
	return false
}

var filterPrecedence = map[string]int{
	"&&": 1, "||": 1,
	"==": 2, "!=": 2, "=~": 2, "!~": 2,
	"<": 3, "<=": 3, ">": 3, ">=": 3,
	"|": 4,
	"^": 5,
	"&": 6,
	"+": 7, "-": 7,
	"*": 8, "/": 8, "%": 8,
}

func filterOperator(rest string) string {
	if len(rest) >= 2 && filterPrecedence[rest[:2]] != 0 {
		return rest[:2]
	}
	if len(rest) > 0 && filterPrecedence[rest[:1]] != 0 {
		return rest[:1]
	}
	return ""
}

func (p *recordFilterParser) expression(precedence, depth int) (filterTerm, error) {
	if depth > 100 {
		return filterTerm{}, fmt.Errorf("expression nesting exceeds 100")
	}
	left, err := p.prefix(depth)
	if err != nil {
		return filterTerm{}, err
	}
	for {
		op := filterOperator(p.remaining())
		level := filterPrecedence[op]
		if level < precedence {
			return left, nil
		}
		p.pos += len(op)
		next := level + 1
		// htslib parses comparisons and equality from right to left.
		if level == 2 || level == 3 {
			next = level
		}
		right, err := p.expression(next, depth+1)
		if err != nil {
			return filterTerm{}, err
		}
		left, err = filterBinaryTerm(left, op, right)
		if err != nil {
			return filterTerm{}, err
		}
	}
}

func (p *recordFilterParser) prefix(depth int) (filterTerm, error) {
	rest := p.remaining()
	if len(rest) == 0 || !strings.ContainsRune("!~+-", rune(rest[0])) {
		return p.atom(depth)
	}
	if depth >= 100 {
		return filterTerm{}, fmt.Errorf("expression nesting exceeds 100")
	}
	p.pos++
	op := rest[:1]
	var arg filterTerm
	var err error
	if op == "!" || op == "~" {
		arg, err = p.prefix(depth + 1)
	} else {
		arg, err = p.atom(depth + 1)
	}
	if err != nil {
		return filterTerm{}, err
	}
	return filterTerm{run: func(r *sam.Record) (filterValue, error) {
		v, err := arg.evaluate(r)
		if err != nil {
			return filterValue{}, err
		}
		return filterUnary(op, v)
	}}, nil
}

var filterNumericLiteral = regexp.MustCompile(`^(?:0[xX](?:[0-9a-fA-F]+\.?[0-9a-fA-F]*|\.[0-9a-fA-F]+)(?:[pP][+-]?[0-9]+)?|(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?|(?i:infinity|inf|nan)\b)`)

func (p *recordFilterParser) atom(depth int) (filterTerm, error) {
	rest := p.remaining()
	if rest == "" {
		return filterTerm{}, fmt.Errorf("expected a value")
	}
	switch rest[0] {
	case '(':
		p.pos++
		value, err := p.expression(1, depth+1)
		if err != nil {
			return filterTerm{}, err
		}
		if !p.consume(')') {
			return filterTerm{}, fmt.Errorf("missing ')'")
		}
		return value, nil
	case '"':
		value, err := p.quoted()
		return filterTerm{literal: filterText(value)}, err
	case '[':
		if len(rest) < 4 || rest[3] != ']' {
			return filterTerm{}, fmt.Errorf("expected a two-character tag such as [NM]")
		}
		tag := rest[1:3]
		p.pos += 4
		return filterTerm{run: func(r *sam.Record) (filterValue, error) {
			return filterTag(r, tag)
		}}, nil
	}

	if literal := filterNumericLiteral.FindString(rest); literal != "" {
		p.pos += len(literal)
		if strings.HasPrefix(strings.ToLower(literal), "0x") && !strings.ContainsAny(literal, "pP") {
			literal += "p0"
		}
		value, err := strconv.ParseFloat(literal, 64)
		if err != nil {
			return filterTerm{}, fmt.Errorf("invalid number %q", literal)
		}
		return filterTerm{literal: filterNumber(value)}, nil
	}
	i := 0
	for i < len(rest) && filterIdentifierByte(rest[i]) {
		i++
	}
	if i == 0 {
		return filterTerm{}, fmt.Errorf("expected a value")
	}
	name := rest[:i]
	p.pos += i
	if i < len(rest) && rest[i] == '(' {
		p.pos++
		return p.function(name, depth)
	}
	return filterField(name, p.header)
}

func filterIdentifierByte(ch byte) bool {
	return ch >= 'a' && ch <= 'z' || ch >= 'A' && ch <= 'Z' ||
		ch >= '0' && ch <= '9' || ch == '_' || ch == '.'
}

func (p *recordFilterParser) quoted() (string, error) {
	var out strings.Builder
	p.pos++
	for p.pos < len(p.input) {
		ch := p.input[p.pos]
		p.pos++
		if ch == '"' {
			return out.String(), nil
		}
		if ch == '\\' && p.pos < len(p.input) {
			ch = p.input[p.pos]
			p.pos++
			switch ch {
			case 'n':
				ch = '\n'
			case 'r':
				ch = '\r'
			case 't':
				ch = '\t'
			case '"', '\\':
			default:
				out.WriteByte('\\')
			}
		}
		out.WriteByte(ch)
	}
	return "", fmt.Errorf("unterminated string")
}

func (p *recordFilterParser) function(name string, depth int) (filterTerm, error) {
	arity := 1
	switch name {
	case "pow", "default":
		arity = 2
	case "avg", "exists", "exp", "length", "log", "min", "max", "sqrt":
	default:
		return filterTerm{}, fmt.Errorf("unknown function %q", name)
	}
	first, err := p.expression(1, depth+1)
	if err != nil {
		return filterTerm{}, err
	}
	var second filterTerm
	if arity == 2 {
		if !p.consume(',') {
			return filterTerm{}, fmt.Errorf("%s expects two arguments", name)
		}
		second, err = p.expression(1, depth+1)
		if err != nil {
			return filterTerm{}, err
		}
	}
	if !p.consume(')') {
		return filterTerm{}, fmt.Errorf("missing ')' after %s arguments", name)
	}
	return filterTerm{run: func(r *sam.Record) (filterValue, error) {
		a, err := first.evaluate(r)
		if err != nil {
			return filterValue{}, err
		}
		b, err := second.evaluate(r)
		if err != nil {
			return filterValue{}, err
		}
		return filterCall(name, a, b)
	}}, nil
}

func filterBinaryTerm(left filterTerm, op string, right filterTerm) (filterTerm, error) {
	var regex *regexp.Regexp
	if (op == "=~" || op == "!~") && right.run == nil && right.literal.kind == filterString {
		compiled, err := regexp.CompilePOSIX(filterCString(right.literal.text))
		if err != nil {
			return filterTerm{}, err
		}
		regex = compiled
	}
	return filterTerm{run: func(r *sam.Record) (filterValue, error) {
		a, err := left.evaluate(r)
		if err != nil {
			return filterValue{}, err
		}
		b, err := right.evaluate(r)
		if err != nil {
			return filterValue{}, err
		}
		return filterBinary(op, a, b, regex)
	}}, nil
}

type filterKind uint8

const (
	filterUndefined filterKind = iota
	filterNumeric
	filterString
	filterNullString
)

type filterValue struct {
	kind    filterKind
	number  float64
	text    string
	present bool // any present tag is true, including an empty string or zero
}

func filterNumber(n float64) filterValue {
	return filterValue{kind: filterNumeric, number: n}
}

func filterText(s string) filterValue {
	return filterValue{kind: filterString, text: s}
}

func filterBool(b bool) filterValue {
	if b {
		return filterNumber(1)
	}
	return filterNumber(0)
}

func (v filterValue) defined() bool {
	return v.kind == filterString || v.kind == filterNumeric && !math.IsNaN(v.number)
}

func (v filterValue) exists() bool {
	return v.present || v.defined()
}

func (v filterValue) truth() bool {
	return v.present || v.kind == filterString || v.defined() && v.number != 0
}

func (v filterValue) isString() bool {
	return v.kind == filterString || v.kind == filterNullString
}

func filterInteger(n float64) bool {
	const limit = 1 << 53
	return n > -limit && n < limit
}

// C string comparisons and regex matches stop at the first zero byte. This
// matters for qual, whose Phred scores can contain zero.
func filterCString(s string) string {
	if i := strings.IndexByte(s, 0); i >= 0 {
		return s[:i]
	}
	return s
}

func filterUnary(op string, v filterValue) (filterValue, error) {
	if op == "!" {
		switch {
		case v.present || v.kind == filterString:
			return filterBool(false), nil
		case !v.defined():
			return filterBool(true), nil
		case filterInteger(v.number):
			return filterBool(int64(v.number) == 0), nil
		default:
			return filterValue{}, fmt.Errorf("operand for ! is outside the integer range")
		}
	}
	if !v.defined() {
		return filterValue{}, nil
	}
	if v.kind != filterNumeric {
		return filterValue{}, fmt.Errorf("operator %s requires a numeric operand", op)
	}
	switch op {
	case "+":
		return filterNumber(v.number), nil
	case "-":
		return filterNumber(-v.number), nil
	case "~":
		if filterInteger(v.number) {
			return filterNumber(float64(^int64(v.number))), nil
		}
	}
	return filterValue{}, nil
}

func filterBinary(op string, a, b filterValue, regex *regexp.Regexp) (filterValue, error) {
	switch op {
	case "&&":
		return filterBool(a.truth() && b.truth()), nil
	case "||":
		return filterBool(a.truth() || b.truth()), nil
	case "=~", "!~":
		if !a.isString() || !b.isString() {
			return filterValue{}, fmt.Errorf("operator %s requires strings", op)
		}
		if !a.defined() || !b.defined() {
			return filterValue{}, nil
		}
		if regex == nil {
			var err error
			regex, err = regexp.CompilePOSIX(filterCString(b.text))
			if err != nil {
				return filterValue{}, err
			}
		}
		return filterBool(regex.MatchString(filterCString(a.text)) == (op == "=~")), nil
	}
	if !a.defined() || !b.defined() {
		return filterValue{}, nil
	}
	switch op {
	case "==", "!=", "<", "<=", ">", ">=":
		if a.kind != b.kind {
			return filterBool(op == "!="), nil
		}
		if a.kind == filterString {
			n := strings.Compare(filterCString(a.text), filterCString(b.text))
			return filterCompare(op, float64(n), 0), nil
		}
		return filterCompare(op, a.number, b.number), nil
	}
	if a.kind != filterNumeric || b.kind != filterNumeric {
		return filterValue{}, fmt.Errorf("operator %s requires numeric operands", op)
	}
	x, y := a.number, b.number
	switch op {
	case "+":
		return filterNumber(x + y), nil
	case "-":
		return filterNumber(x - y), nil
	case "*":
		return filterNumber(x * y), nil
	case "/":
		return filterNumber(x / y), nil
	case "%":
		if filterInteger(x) && filterInteger(y) && int64(y) != 0 {
			return filterNumber(float64(int64(x) % int64(y))), nil
		}
		return filterValue{}, nil
	}
	if !filterInteger(x) || !filterInteger(y) {
		return filterValue{}, fmt.Errorf("operands for %s are outside the integer range", op)
	}
	switch op {
	case "&":
		return filterNumber(float64(int64(x) & int64(y))), nil
	case "^":
		return filterNumber(float64(int64(x) ^ int64(y))), nil
	case "|":
		return filterNumber(float64(int64(x) | int64(y))), nil
	default:
		return filterValue{}, fmt.Errorf("unknown operator %q", op)
	}
}

func filterCompare(op string, a, b float64) filterValue {
	switch op {
	case "==":
		return filterBool(a == b)
	case "!=":
		return filterBool(a != b)
	case "<":
		return filterBool(a < b)
	case "<=":
		return filterBool(a <= b)
	case ">":
		return filterBool(a > b)
	default:
		return filterBool(a >= b)
	}
}

func filterCall(name string, a, b filterValue) (filterValue, error) {
	switch name {
	case "default":
		if a.exists() {
			return a, nil
		}
		return b, nil
	case "exists":
		return filterBool(a.exists()), nil
	case "pow":
		if !a.defined() || !b.defined() {
			return filterValue{}, nil
		}
		if a.isString() || b.isString() {
			return filterValue{}, fmt.Errorf("pow requires numeric arguments")
		}
		a.number = math.Pow(a.number, b.number)
		if math.IsNaN(a.number) {
			a.present = false
		}
		return a, nil
	case "exp", "log", "sqrt":
		if a.kind == filterUndefined {
			return a, nil
		}
		f := math.Exp
		if name == "log" {
			f = math.Log
		} else if name == "sqrt" {
			f = math.Sqrt
		}
		a.kind = filterNumeric
		a.number = f(a.number)
		if math.IsNaN(a.number) {
			a.present = false
		}
		return a, nil
	}
	if !a.isString() {
		return filterValue{}, fmt.Errorf("%s requires a string argument", name)
	}
	a.kind = filterNumeric
	if name == "length" {
		a.number = float64(len(a.text))
		return a, nil
	}
	var sum float64
	minimum, maximum := 255, 0
	for i := 0; i < len(a.text); i++ {
		ch := int(a.text[i])
		sum += float64(ch)
		minimum = min(minimum, ch)
		maximum = max(maximum, ch)
	}
	switch {
	case name == "avg" && len(a.text) > 0:
		a.number = sum / float64(len(a.text))
	case name == "avg":
		a.number = 0
	case len(a.text) == 0:
		a.number = math.NaN()
	case name == "min":
		a.number = float64(minimum)
	default:
		a.number = float64(maximum)
	}
	return a, nil
}
