package main

import "testing"

func TestPrimer(t *testing.T) {
	r := primer("ATGCGCATGCGCATGC")
	if r["length"] != 16 || r["gc_clamp"] != true {
		t.Fatalf("unexpected %v", r)
	}
	if reverseComplement("ATGC") != "GCAT" {
		t.Fatal("reverse complement wrong")
	}
}
