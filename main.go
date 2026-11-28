package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
)

var (
	_ = bufio.NewScanner
	_ = json.Marshal
	_ = math.Max
	_ = sort.Strings
	_ = strconv.Itoa
)

type Fasta struct {
	ID  string `json:"id"`
	Seq string `json:"sequence"`
}

func readFasta(path string) ([]Fasta, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []Fasta
	var current *Fasta
	scanner := bufio.NewScanner(f)
	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if strings.HasPrefix(line, ">") {
			out = append(out, Fasta{ID: strings.TrimSpace(line[1:])})
			current = &out[len(out)-1]
			continue
		}
		if current != nil && line != "" {
			current.Seq += strings.ToUpper(line)
		}
	}
	return out, scanner.Err()
}

func firstSeq(path string) (Fasta, error) {
	items, err := readFasta(path)
	if err != nil {
		return Fasta{}, err
	}
	if len(items) == 0 {
		return Fasta{}, fmt.Errorf("no sequences in %s", path)
	}
	return items[0], nil
}

func emit(v any) {
	b, _ := json.MarshalIndent(v, "", "  ")
	fmt.Println(string(b))
}

func die(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func usage(tool string) {
	fmt.Printf("usage: %s <input.fasta>\n", tool)
	os.Exit(2)
}

func primer(seq string) map[string]any {
	seq = strings.ToUpper(seq)
	gc := strings.Count(seq, "G") + strings.Count(seq, "C")
	at := strings.Count(seq, "A") + strings.Count(seq, "T")
	tm := 0.0
	if len(seq) >= 14 {
		tm = 64.9 + 41*(float64(gc)-16.4)/float64(len(seq))
	} else {
		tm = 2*float64(at) + 4*float64(gc)
	}
	clamp := strings.HasSuffix(seq, "G") || strings.HasSuffix(seq, "C")
	hairpin := false
	for i := 0; i+4 < len(seq); i++ {
		for j := i + 4; j+3 < len(seq); j++ {
			if seq[i:i+3] == reverseComplement(seq[j:j+3]) {
				hairpin = true
			}
		}
	}
	return map[string]any{"sequence": seq, "length": len(seq), "gc_percent": 100 * float64(gc) / float64(max(len(seq),1)), "tm_c": tm, "gc_clamp": clamp, "hairpin_risk": hairpin}
}

func reverseComplement(s string) string {
	out := make([]byte, len(s))
	for i, c := range []byte(s) {
		switch c {
		case 'A': out[len(s)-1-i] = 'T'
		case 'T': out[len(s)-1-i] = 'A'
		case 'G': out[len(s)-1-i] = 'C'
		case 'C': out[len(s)-1-i] = 'G'
		default: out[len(s)-1-i] = c
		}
	}
	return string(out)
}

func max(a, b int) int {
	if a > b {
		return a
	}
	return b
}

func main() {
	if len(os.Args) < 2 {
		fmt.Println("usage: primer-tm <PRIMER_SEQUENCE>")
		os.Exit(2)
	}
	emit(primer(os.Args[1]))
}
