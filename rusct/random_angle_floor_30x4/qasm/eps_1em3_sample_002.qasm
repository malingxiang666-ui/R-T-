OPENQASM 2.0;
include "qelib1.inc";

qreg q[1];
qreg a[1];
cx q[0],a[0];
t a[0];
h a[0];
t a[0];
h a[0];
t a[0];
sdg a[0];
h a[0];
t a[0];
h a[0];
s a[0];
cx q[0],a[0];
rus a[0]==0;