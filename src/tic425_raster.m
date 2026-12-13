// macOS-only supplement to the file-name, metadata and text searches.
// Read size-prefixed PNG bytes and return one JSON array per image on stdout.
#import <Foundation/Foundation.h>
#import <Vision/Vision.h>
#include <stdint.h>
#include <stdio.h>

int main(void) {
    uint32_t count;
    while (fread(&count, sizeof(count), 1, stdin) == 1) {
        @autoreleasepool {
            count = CFSwapInt32LittleToHost(count);
            if (!count || count > 50u * 1024 * 1024) return 2;
            NSMutableData *data = [NSMutableData dataWithLength:count];
            if (fread(data.mutableBytes, 1, count, stdin) != count) return 3;
            VNRecognizeTextRequest *request = [[VNRecognizeTextRequest alloc] init];
            request.recognitionLevel = VNRequestTextRecognitionLevelAccurate;
            request.recognitionLanguages = @[@"en-US"];
            request.usesLanguageCorrection = NO;
            VNImageRequestHandler *handler = [[VNImageRequestHandler alloc] initWithData:data options:@{}];
            NSError *error = nil;
            if (![handler performRequests:@[request] error:&error]) {
                fprintf(stderr, "Image text recognition returned error %ld\n", (long)error.code);
                return 4;
            }
            NSMutableArray *boxes = [NSMutableArray array];
            for (VNRecognizedTextObservation *obs in request.results) {
                VNRecognizedText *idText = [obs topCandidates:1].firstObject;
                if (idText) [boxes addObject:@[idText.string, @(idText.confidence)]];
            }
            NSData *reply = [NSJSONSerialization dataWithJSONObject:boxes options:0 error:&error];
            if (!reply) return 5;
            fwrite(reply.bytes, 1, reply.length, stdout);
            fputc('\n', stdout);
            fflush(stdout);
        }
    }
    return ferror(stdin) ? 6 : 0;
}
