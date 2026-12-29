// Read-only, aggregate HID temperature sensors on the benchmark Mac.
// The HID API can be unavailable. Report missing sensors rather than a zero.
#import <Foundation/Foundation.h>
extern CFTypeRef IOHIDEventSystemClientCreate(CFAllocatorRef);
extern void IOHIDEventSystemClientSetMatching(CFTypeRef, CFDictionaryRef);
extern CFArrayRef IOHIDEventSystemClientCopyServices(CFTypeRef);
extern CFTypeRef IOHIDServiceClientCopyProperty(CFTypeRef, CFStringRef);
extern CFTypeRef IOHIDServiceClientCopyEvent(CFTypeRef, int64_t, int32_t, int64_t);
extern double IOHIDEventGetFloatValue(CFTypeRef, int32_t);
int main(void) { @autoreleasepool {
    CFTypeRef client = IOHIDEventSystemClientCreate(NULL);
    if (!client) return 2;
    IOHIDEventSystemClientSetMatching(client, (__bridge CFDictionaryRef)
        @{@"PrimaryUsagePage":@0xff00, @"PrimaryUsage":@5});
    NSArray *list = CFBridgingRelease(IOHIDEventSystemClientCopyServices(client));
    NSMutableDictionary *stats = [NSMutableDictionary dictionary];
    for (id svc in list) {
        CFTypeRef s = (__bridge CFTypeRef)svc;
        NSString *name = CFBridgingRelease(IOHIDServiceClientCopyProperty(s, CFSTR("Product")));
        CFTypeRef event = IOHIDServiceClientCopyEvent(s, 15, 0, 0);
        if (!event) continue;
        double value = IOHIDEventGetFloatValue(event, 15<<16);
        CFRelease(event);
        if (name && value > 0 && value < 140) stats[name] = @(value);
    }
    CFRelease(client);
    stats[@"thermal_state"] = @([NSProcessInfo processInfo].thermalState);
    NSData *data = [NSJSONSerialization dataWithJSONObject:stats options:0 error:nil];
    fwrite(data.bytes, 1, data.length, stdout);
    puts("");
} return 0; }
