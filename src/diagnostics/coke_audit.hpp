#pragma once
#include "io/network.hpp"
#include "io/snapshot.hpp"
#include <ostream>
namespace ccr {
struct CokeAudit { int checks=0,excluded=0,mismatches=0,activity_checks=0,activity_differences=0,coefficient_checks=0; double max_error=0,max_activity_error=0; };
CokeAudit audit_coke(const Network&,const Snapshot&,std::ostream&);
}
