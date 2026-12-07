#!/usr/bin/env ruby
# Adapted from Bayesian simple security games v0.1.0. See LICENSE.md.
require "fileutils"
require "securerandom"
require "time"
require "yaml"

kind, question = ARGV
kinds = %w[question attempt result review decision]
uuid = /\A[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}\z/
usage = "usage: ruby scripts/new_record.rb {#{kinds.join('|')}} NODE"
abort usage unless ARGV.length == 2 && kinds.include?(kind) && (question == "R" || question.match?(uuid))

Dir.chdir(File.expand_path("..", __dir__))
id = SecureRandom.uuid
record = {
  "schema" => 1,
  "id" => id,
  "kind" => kind,
  "title" => "",
  (kind == "question" ? "parent" : "question") => question,
  "at" => Time.now.utc.iso8601,
  "by" => [{ "id" => "", "roles" => [] }],
  "ai_use" => "unknown",
  "tools" => []
}

body = ""
case kind
when "question"
  record["criterion"] = ""
when "attempt"
  record["phase"] = "started"
  body = <<~MARKDOWN
    ## Approach

    <!-- Summarize what you tried or plan to try. Link relevant inputs, commands, and earlier attempts. -->

    ## Progress

    <!-- Say what the work established, what remains open, and why it paused if applicable. -->

    ## Next check

    <!-- If there is a next check, say what would let someone proceed. Link the materials or say where to get them and what access is needed. -->
  MARKDOWN
when "result"
  record["outcome"] = "partial"
  body = <<~MARKDOWN
    ## Finding

    <!-- State the result, the reasoning, and where it applies. -->

    ## Evidence and verification

    <!-- Link the exact revision of the supporting proof, fixture, or replay and any review. Say what was checked and what is still open. For a correction, link any earlier witness that still applies. -->
  MARKDOWN
when "review"
  record.merge!("target" => "", "verdict" => "supports", "criterion_revision" => question, "verification" => "")
when "decision"
  record.merge!("action" => "", "basis" => [])
end

FileUtils.mkdir_p("records")
path = "records/#{id}.md"
File.open(path, File::WRONLY | File::CREAT | File::EXCL) do |file|
  file.write(record.to_yaml + "---\n\n" + body)
end
puts "#{path}\nFill in the header and Markdown body, then run ruby scripts/build_map.rb."
