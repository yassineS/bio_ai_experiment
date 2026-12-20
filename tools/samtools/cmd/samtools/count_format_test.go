package main

import "testing"

func TestParseCountFormat(t *testing.T) {
	for _, tc := range []struct{ input, key, value string }{
		{"NO_REF", "no_ref", "1"}, {"required_fields=06", "required_fields", "6"},
		{"reference=a=b", "reference", "a=b"}, {"filter=mapq>=40", "filter", "mapq>=40"},
		{"block_size=2K", "block_size", "2048"}, {"cache_size=1m", "cache_size", "1048576"},
		{"embed_ref=-1", "embed_ref", "-1"}, {"multi_seq_per_slice=-1", "multi_seq_per_slice", "-1"},
		{"required_fields=", "required_fields", "0"}, {"filter=", "filter", ""},
	} {
		k, v, err := parseCountFormat(tc.input)
		if k != tc.key || v != tc.value || err != nil {
			t.Errorf("%q got (%q,%q,%v)", tc.input, k, v, err)
		}
	}
	for _, arg := range []string{"not_an_option", "Decode_MD=1", "ignore_md5=2", "cache_size=1g", "block_size=2G", "block_size=K", "required_fields=8192", "required_fields=0x06", "nthreads=-1", "slices_per_container=513", "seqs_per_slice=0", "level=-2"} {
		if _, _, err := parseCountFormat(arg); err == nil {
			t.Errorf("accepted %q", arg)
		}
	}
}
