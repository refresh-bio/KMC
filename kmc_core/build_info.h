#pragma once

#include <string>

//the program for the help and the history of a database, e.g. "kmc 3.2.4 (git a096536)"; "-dirty" after the commit: built with
//uncommitted changes, "git unknown": built outside a git repository
namespace KMC //a program that uses KMC as a library may have its own such function
{
	std::string program_version(const std::string& name_and_version);
}
