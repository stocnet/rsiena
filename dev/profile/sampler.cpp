// Minimal in-process sampling profiler for R on Windows x64.
// dyn.load("sampler.dll"); .C("sampler_start", as.integer(intervalMs));
// ... ; .C("sampler_stop", "out.txt")
// Output: one line per sample: module!offset addresses from leaf to root.
#include <windows.h>
#include <psapi.h>
#include <cstdio>
#include <vector>
#include <atomic>
#include <map>
#include <string>

static HANDLE gTarget = 0;
static HANDLE gThread = 0;
static std::atomic<bool> gRun(false);
static int gInterval = 1;
// flat buffer, allocated before sampling: no allocation while the target
// thread is suspended (it may hold the heap lock). Each sample: depth, then
// the addresses.
static const size_t kBuffer = (size_t) 1 << 26;
static DWORD64 * gBuf = 0;
static size_t gUsed = 0;

static DWORD WINAPI samplerLoop(LPVOID)
{
	timeBeginPeriod(1);
	while (gRun)
	{
		Sleep(gInterval);
		if (gUsed + 100 > kBuffer) continue;
		if (SuspendThread(gTarget) == (DWORD) -1) continue;
		CONTEXT ctx;
		ctx.ContextFlags = CONTEXT_FULL;
		size_t start = gUsed;
		DWORD64 * out = gBuf + start + 1;
		int n = 0;
		if (GetThreadContext(gTarget, &ctx))
		{
			for (int depth = 0; depth < 80 && ctx.Rip; depth++)
			{
				out[n++] = ctx.Rip;
				DWORD64 base = 0;
				PRUNTIME_FUNCTION fe = RtlLookupFunctionEntry(ctx.Rip, &base, NULL);
				if (!fe)
				{
					// leaf function: return address at rsp
					ctx.Rip = *(DWORD64 *) ctx.Rsp;
					ctx.Rsp += 8;
				}
				else
				{
					PVOID handlerData; DWORD64 establisher;
					RtlVirtualUnwind(UNW_FLAG_NHANDLER, base, ctx.Rip, fe, &ctx,
						&handlerData, &establisher, NULL);
				}
			}
		}
		ResumeThread(gTarget);
		gBuf[start] = n;
		gUsed = start + 1 + n;
	}
	timeEndPeriod(1);
	return 0;
}

extern "C" __declspec(dllexport) void sampler_start(int * interval)
{
	gInterval = *interval;
	DuplicateHandle(GetCurrentProcess(), GetCurrentThread(),
		GetCurrentProcess(), &gTarget, THREAD_ALL_ACCESS, FALSE, 0);
	if (!gBuf) gBuf = new DWORD64[kBuffer];
	gUsed = 0;
	gRun = true;
	gThread = CreateThread(NULL, 0, samplerLoop, NULL, 0, NULL);
	SetThreadPriority(gThread, THREAD_PRIORITY_TIME_CRITICAL);
}

extern "C" __declspec(dllexport) void sampler_stop(char ** path)
{
	gRun = false;
	WaitForSingleObject(gThread, INFINITE);
	CloseHandle(gThread);
	CloseHandle(gTarget);
	FILE * f = fopen(*path, "w");
	std::map<HMODULE, std::string> names;
	for (size_t pos = 0; pos < gUsed; pos += 1 + gBuf[pos])
	{
		for (size_t k = 0; k < gBuf[pos]; k++)
		{
			DWORD64 a = gBuf[pos + 1 + k];
			HMODULE m = 0;
			GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
				GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT, (LPCSTR) a, &m);
			std::string & n = names[m];
			if (n.empty())
			{
				char buf[MAX_PATH] = "?";
				if (m) GetModuleFileNameA(m, buf, MAX_PATH);
				const char * b = strrchr(buf, '\\');
				n = b ? b + 1 : buf;
			}
			fprintf(f, "%s!%llx ", n.c_str(),
				(unsigned long long) (a - (DWORD64) m));
		}
		fputc('\n', f);
	}
	fclose(f);
}
