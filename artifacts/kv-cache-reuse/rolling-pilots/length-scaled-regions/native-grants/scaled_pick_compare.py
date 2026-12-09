#!/usr/bin/env python3
import scaled_pick as a
import slack as sl
sl.a=a
sl.verify=a.verify
a.verify=sl.compared
a.main()
