#include "build_info.h"

//GIT_COMMIT is defined by Makefile and git_commit.targets (Visual Studio), without quotes. It is used only in this file,
//which is compiled again when the commit changes; elsewhere it could be out of date.
#define BUILD_INFO_STRINGIFY_IMPL(x) #x
#define BUILD_INFO_STRINGIFY(x) BUILD_INFO_STRINGIFY_IMPL(x)

std::string KMC::program_version(const std::string& name_and_version)
{
#ifdef GIT_COMMIT
	const std::string commit = BUILD_INFO_STRINGIFY(GIT_COMMIT);
#else
	const std::string commit;
#endif
	return name_and_version + " (git " + (commit.empty() ? "unknown" : commit) + ")";
}
